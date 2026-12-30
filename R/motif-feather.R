feather_projection_index <- function(path, regions) {
  size <- file.size(path)
  con <- file(path, "rb")
  on.exit(close(con))
  read <- function(at, bytes) {
    if (!is.finite(at) || at < 0 || at + bytes > size || bytes > 192 * 1024^2) {
      stop("Invalid IPC range.")
    }
    seek(con, at)
    buf <- readBin(con, "raw", n = bytes)
    if (length(buf) != bytes) {
      stop("Incomplete IPC range.")
    }
    buf
  }
  number <- function(at, bytes = 4L) {
    sum(as.numeric(read(at, bytes)) * 256^(seq_len(bytes) - 1L))
  }
  tryCatch(
    {
      if (
        !identical(read(0, 6L), charToRaw("ARROW1")) ||
          !identical(read(size - 6, 6L), charToRaw("ARROW1"))
      ) {
        return(NULL)
      }
      length_footer <- number(size - 10)
      start <- size - 10 - length_footer
      root <- start + number(start)
      delta <- number(root)
      vt <- root - if (delta >= 2^31) delta - 2^32 else delta
      if (number(vt, 2L) < 12) {
        return(NULL)
      }
      slot <- root + number(vt + 10, 2L)
      batches <- slot + number(slot)
      if (number(batches) != 1) {
        return(NULL)
      }
      at <- number(batches + 4, 8L)
      meta <- number(batches + 12)
      body <- number(batches + 20, 8L)
      if (
        at + meta + body > start ||
          number(at) != 2^32 - 1 ||
          number(at + 4) != meta - 8
      ) {
        return(NULL)
      }
      kernel <- Rcpp::Module("scop_native", PACKAGE = "scop")
      info <- kernel$feather_index(
        read(start, length_footer),
        read(at + 8, meta - 8),
        regions
      )
      if (
        is.null(info) ||
          any(rowSums(info$spans) > body) ||
          any(info$spans[, 2L] > 2^26)
      ) {
        return(NULL)
      }
      info$spans[, 1L] <- info$spans[, 1L] + at + meta
      info
    },
    error = function(e) NULL
  )
}

feather_column_reader <- function(info, con) {
  codec <- if (info$codec >= 0L) c("lz4_frame", "zstd")[info$codec + 1L]
  decode <- function(data, bytes) {
    stream <- arrow::CompressedInputStream$create(
      arrow::BufferReader$create(data),
      codec
    )
    on.exit(stream$close())
    result <- stream$Read(bytes + 1)$data()
    if (length(result) != bytes) {
      stop("Incomplete Feather buffer.")
    }
    result
  }
  n <- info$rows
  last <- nrow(info$spans)
  buffer <- function(indices, bytes) {
    stored <- info$spans[indices, 2L]
    if (any(stored > bytes + 65536)) {
      stop("Unexpected Feather buffer size.")
    }
    chunks <- lapply(indices, function(i) {
      span <- info$spans[i, ]
      seek(con, span[1L])
      raw <- readBin(con, "raw", n = span[2L])
      if (length(raw) != span[2L]) {
        stop("Incomplete Feather buffer.")
      }
      raw
    })
    if (length(codec)) {
      if (any(stored < 8L)) {
        stop("Incomplete Feather buffer header.")
      }
      headers <- vapply(
        chunks,
        function(x) {
          if (all(x[1:8] == as.raw(255))) {
            -1
          } else {
            sum(as.numeric(x[1:8]) * 256^(0:7))
          }
        },
        numeric(1L)
      )
      chunks <- lapply(chunks, function(x) x[-(1:8)])
      compressed <- which(headers != -1)
      if (length(compressed)) {
        sizes <- headers[compressed]
        if (
          any(
            sizes != bytes &
              (indices[compressed] != last | sizes != ceiling(bytes / 8) * 8)
          )
        ) {
          stop("Inconsistent Feather buffer length.")
        }
        if (info$codec == 1L && length(compressed) == length(indices)) {
          result <- decode(do.call(c, chunks), sum(sizes))
          if (length(result) > length(indices) * bytes) {
            return(result[seq_len(bytes)])
          }
          return(result)
        }
        chunks[compressed] <- Map(decode, chunks[compressed], sizes)
      }
    }
    if (
      any(
        lengths(chunks) != bytes &
          (indices != last | lengths(chunks) != ceiling(bytes / 8) * 8)
      )
    ) {
      stop("Inconsistent Feather buffer length.")
    }
    do.call(c, chunks)[seq_len(bytes * length(indices))]
  }
  offsets <- readBin(
    buffer(last - 1L, 4 * (n + 1)),
    "integer",
    n + 1L,
    endian = "little"
  )
  if (
    anyNA(offsets) ||
      offsets[1L] != 0L ||
      is.unsorted(offsets) ||
      offsets[n + 1L] > 2^26
  ) {
    stop("Invalid Feather motif offsets.")
  }
  ids <- rawToChar(buffer(last, offsets[n + 1L]))
  if (nchar(ids, type = "bytes") != nchar(ids)) {
    stop("Non-ASCII motif identifiers.")
  }
  read <- function(i, index) {
    data <- readBin(
      buffer(i, 4 * n),
      if (info$integer) "integer" else "numeric",
      n * length(i),
      size = 4L,
      endian = "little"
    )
    dim(data) <- c(n, length(i))
    data[index, , drop = FALSE]
  }
  list(
    ids = substring(ids, offsets[seq_len(n)] + 1L, offsets[-1L]),
    read = read
  )
}

feather_batch_rows <- function(path) {
  size <- file.size(path)
  con <- file(path, "rb")
  on.exit(close(con))
  number <- function(at, bytes = 4L) {
    if (!is.finite(at) || at < 0 || at + bytes > size) {
      stop("Invalid IPC offset.")
    }
    seek(con, at)
    buf <- readBin(con, "raw", n = bytes)
    if (length(buf) != bytes) {
      stop("Incomplete IPC metadata.")
    }
    sum(as.numeric(buf) * 256^(seq_len(bytes) - 1L))
  }
  target <- function(at) at + number(at)
  field <- function(at, index) {
    delta <- number(at)
    table <- at - if (delta >= 2^31) delta - 2^32 else delta
    slot <- 4 + 2 * index
    if (slot + 2 > number(table, 2L)) {
      stop("Missing IPC field.")
    }
    offset <- number(table + slot, 2L)
    if (!offset) {
      stop("Missing IPC offset.")
    }
    at + offset
  }
  tryCatch(
    {
      if (!identical(readBin(con, "raw", 6L), charToRaw("ARROW1"))) {
        return(NULL)
      }
      footer <- target(size - 10 - number(size - 10))
      batches <- target(field(footer, 3L))
      n <- number(batches)
      if (!n || n > 64L) {
        return(NULL)
      }
      sum(vapply(
        seq_len(n),
        function(i) {
          start <- number(batches + 4 + (i - 1) * 24, 8L)
          prefix <- if (number(start) == 2^32 - 1) 8 else 4
          message <- target(start + prefix)
          batch <- target(field(message, 2L))
          number(field(batch, 0L), 8L)
        },
        numeric(1L)
      ))
    },
    error = function(e) NULL
  )
}

motif_projections <- new.env(parent = emptyenv())

motif_projection <- function(entry, rows, cols) {
  force(entry)
  force(rows)
  force(cols)
  list(ids = entry$ids[cols], total = entry$total, read = function(i) {
    t(entry$data[cols[i], rows, drop = FALSE])
  })
}

motif_feather <- function(path, regions, motifs, folder) {
  if (!isTRUE(check_r("arrow", install = FALSE, verbose = FALSE)[["arrow"]])) {
    stop("Reading a Feather database requires arrow.")
  }
  if (!length(regions) || anyNA(regions) || anyDuplicated(regions)) {
    stop("Invalid database regions.")
  }
  path <- normalizePath(path, mustWork = TRUE)
  stamp <- file.info(path, extra_cols = FALSE)[c("size", "mtime", "ctime")]
  for (entry in motif_projections$entries) {
    if (!identical(entry$stamp, stamp) || (is.null(motifs) && !entry$all)) {
      next
    }
    rows <- match(regions, entry$regions)
    cols <- if (is.null(motifs)) {
      seq_along(entry$ids)
    } else {
      match(motifs, entry$ids)
    }
    if (length(cols) && !anyNA(rows) && !anyNA(cols) && !anyDuplicated(cols)) {
      return(motif_projection(entry, rows, cols))
    }
  }
  input <- arrow::ReadableFile$create(path)
  on.exit(input$close(), add = TRUE)
  info <- if (stamp$size > 2^28) feather_projection_index(path, regions)
  direct <- if (!is.null(info)) {
    source_file <- file(path, "rb")
    on.exit(close(source_file), add = TRUE)
    tryCatch(feather_column_reader(info, source_file), error = function(e) NULL)
  }
  if (!is.null(direct)) {
    total <- info$total
    all_ids <- direct$ids
  } else {
    reader <- arrow::FeatherReader$create(input)
    total <- length(reader$schema) - 1L
    hint <- if (total > 100000L) feather_batch_rows(path)
    combined <- !is.null(hint) &&
      hint > 0 &&
      length(regions) <= 8192L &&
      hint * length(regions) <= 2^25
    if (combined) {
      projection <- reader$Read(c("motifs", regions))
      rm(reader)
      gc(verbose = FALSE)
      tab <- as.data.frame(projection)
      all_ids <- as.character(tab[["motifs"]])
      if (length(all_ids) != hint) stop("Inconsistent Feather record count.")
    } else {
      all_ids <- as.character(as.data.frame(reader$Read("motifs"))[[1L]])
    }
  }
  ids <- motifs %||% all_ids
  index <- match(ids, all_ids)
  if (
    !length(index) ||
      anyNA(index) ||
      anyDuplicated(index) ||
      anyDuplicated(all_ids)
  ) {
    stop("Expected unique matching Feather motif IDs.")
  }
  width <- max(1L, min(128L, floor(2^20 / length(regions))))
  tile <- ceiling(seq_along(ids) / width)
  groups <- split(seq_along(index), tile)
  files <- file.path(folder, seq_along(groups))
  nr <- length(regions)
  cache <- as.double(nr) * length(index) <= 2^23
  batch <- max(1L, min(8192L, floor(2^25 / length(all_ids))))
  if (!is.null(direct)) {
    batch <- min(batch, 128L, max(1L, floor(2^20 / length(all_ids))))
  }
  if (cache && nr > batch) {
    data <- matrix(0, length(index), nr)
  }
  for (j in split(seq_along(regions), ceiling(seq_along(regions) / batch))) {
    if (!is.null(direct)) {
      values <- direct$read(j, index)
    } else {
      if (!combined) {
        tab <- as.data.frame(reader$Read(regions[j]))
      }
      pos <- match(regions[j], names(tab))
      if (anyNA(pos)) {
        stop("Missing region IDs in Feather database.")
      }
      values <- vapply(pos, function(i) tab[[i]][index], numeric(length(index)))
    }
    dim(values) <- c(length(index), length(j))
    if (cache) {
      if (nr <= batch) {
        data <- values
      } else {
        data[, j] <- values
      }
      next
    }
    for (k in seq_along(groups)) {
      con <- file(files[k], "ab")
      tryCatch(
        writeBin(as.double(values[groups[[k]], , drop = FALSE]), con),
        finally = close(con)
      )
    }
  }
  if (is.null(direct)) {
    if (combined) {
      rm(projection)
    } else {
      rm(reader)
    }
    rm(tab)
  }
  rm(values, all_ids)
  if (cache) {
    entry <- list(
      stamp = stamp,
      regions = regions,
      ids = ids,
      total = total,
      all = is.null(motifs),
      data = data
    )
    motif_projections$entries <- c(
      list(entry),
      utils::head(motif_projections$entries, 1L)
    )
    return(motif_projection(entry, seq_len(nr), seq_along(ids)))
  }
  read <- function(i) {
    result <- matrix(0, nr, length(i))
    for (k in unique(tile[i])) {
      cols <- which(tile[i] == k)
      n <- length(groups[[k]])
      data <- readBin(files[k], "double", n = n * as.double(nr))
      if (length(data) != n * as.double(nr)) {
        stop("Incomplete motif block.")
      }
      dim(data) <- c(n, nr)
      result[, cols] <- t(data[(i[cols] - 1L) %% width + 1L, , drop = FALSE])
    }
    result
  }
  list(ids = ids, total = total, read = read)
}
