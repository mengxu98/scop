#' @title Write a self-contained benchmark report
#'
#' @md
#' @description
#' Review existing measurements, study design, method comparisons, resource
#' use and quality checks in a single offline HTML file. The report uses the
#' recorded summaries and [BenchmarkPlot()] without fitting methods again.
#'
#' @param object A result from [RunBenchmark()], [EvaluateBenchmark()],
#'   [TuneBenchmark()], a collection or a list of compatible results. Cross-validation collections
#'   retain the counts and seeds of each partition.
#' @param output_file Destination HTML file in an existing directory.
#' @param overwrite Replace an existing report. Defaults to `FALSE`.
#'
#' @details
#' Use the interactive filters and search fields to select table rows. CSV
#' downloads follow the current selection. Plots and inferential estimates
#' retain their original comparison set. Download figures as PNG and the
#' recorded settings as JSON. Generating a report does not require an HTML
#' server, a network connection or a document compiler. Tables and figures
#' are readable without JavaScript. Enable it for filtering and CSV export.
#'
#' Expression matrices, cell identifiers, raw errors, individual predictions
#' and local data paths are omitted. Custom datasets and sample units receive
#' anonymous display names. The report retains method and metric labels,
#' aggregate measurements, public dataset descriptions and selected settings.
#' Check these fields before sharing. Private inputs and omitted arguments
#' must be supplied separately for a full rerun.
#'
#' @return The absolute path to the HTML file, invisibly.
#' @seealso [BenchmarkPlot()], [benchmark_collection]
#' @export
#' @examples
#' truth <- c(a = "A", b = "A", c = "B", d = "B")
#' result <- EvaluateBenchmark(list(first = truth, second = c(a = "A", b = "B",
#'   c = "B", d = "B")), "annotation", truth)
#' report <- BenchmarkReport(result, tempfile(fileext = ".html"))
#' file.exists(report)
BenchmarkReport <- function(object, output_file, overwrite = FALSE) {
  validate_scalar_string(output_file, "output_file")
  validate_scalar_flag(overwrite, "overwrite")
  if (
    !grepl("\\.html?$", output_file, ignore.case = TRUE) ||
      dir.exists(output_file)
  ) {
    stop("Choose an HTML file for output_file.", call. = FALSE)
  }
  folder <- normalizePath(dirname(output_file), mustWork = TRUE)
  destination <- file.path(folder, basename(output_file))
  if (file.exists(destination) && !overwrite) {
    stop(
      "The report already exists. Set overwrite = TRUE to replace it.",
      call. = FALSE
    )
  }
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  if (benchmark_result_list(object)) {
    object <- benchmark_pool(object)
  }
  if (inherits(object, "benchmark_tuning")) {
    report <- benchmark_report_tuning(object)
  } else {
    if (benchmark_is_result(object)) {
      object <- benchmark_get_result(object)
      object <- benchmark_combine(object, n_bootstrap = 0L)
    }
    if (!inherits(object, "benchmark_collection")) {
      stop(
        "Supply a benchmark result, collection or tuning record.",
        call. = FALSE
      )
    }
    object <- benchmark_checked_collection(object)
    report <- benchmark_report_collection(object)
  }
  report$figures <- benchmark_report_figures(object, report)
  html <- benchmark_report_html(report)
  file <- tempfile(pattern = ".benchmark-", tmpdir = folder, fileext = ".html")
  on.exit(unlink(file), add = TRUE)
  bytes <- charToRaw(enc2utf8(html))
  writeBin(bytes, file)
  if (!identical(as.numeric(file.size(file)), as.numeric(length(bytes)))) {
    stop("The report was truncated.", call. = FALSE)
  }
  ok <- if (overwrite) {
    file.rename(file, destination)
  } else {
    file.link(file, destination)
  }
  if (!ok) {
    stop("Could not install the report at output_file.", call. = FALSE)
  }
  invisible(destination)
}

benchmark_report_image <- function(plot, width = 9, height = 4.8) {
  path <- tempfile(pattern = "benchmark-figure-", fileext = ".png")
  on.exit(unlink(path), add = TRUE)
  thisplot::save_figure(
    plot,
    path,
    formats = "png",
    width = width,
    height = height,
    units = "in",
    dpi = 160,
    family = "sans"
  )
  if (!file.exists(path) || !file.size(path)) {
    stop("The benchmark figure was not written.", call. = FALSE)
  }
  gsub(
    "[[:space:]]",
    "",
    jsonlite::base64_enc(readBin(path, "raw", file.size(path)))
  )
}

benchmark_report_figures <- function(x, report) {
  draw <- function(section, title, plot, height = 4.8) {
    list(
      title = title,
      section = section,
      png = benchmark_report_image(plot, height = height)
    )
  }
  if (inherits(x, "benchmark_tuning")) {
    panels <- BenchmarkPlot(
      x,
      plot_type = c("search", "stability", "test"),
      combine = FALSE
    )
    for (key in c("search", "test")) {
      if (length(unique(panels[[key]]$data$outer)) > 1L) {
        label <- stats::setNames(
          paste("Outer", seq_along(unique(x$test_summary$outer))),
          unique(x$test_summary$outer)
        )
        panels[[key]] <- panels[[key]] +
          ggplot2::facet_wrap(~outer, labeller = ggplot2::as_labeller(label))
      }
    }
    return(list(
      search = draw("overview", "Validation trials", panels$search),
      stability = draw(
        "performance",
        "Stability of selection",
        panels$stability
      ),
      test = draw("comparison", "Scores on held-out partitions", panels$test)
    ))
  }
  ms <- x$method_summary
  valid <- unique(ms$metric[is.finite(ms$median)])
  keys <- intersect(x$default_metrics, valid)
  views <- list()
  height <- min(18, max(3.4, 1.7 + .5 * length(report$methods)))
  if (length(keys)) {
    views$main <- draw(
      "overview",
      "Performance on the saved metrics",
      BenchmarkPlot(x, plot_type = "bar", metrics = keys),
      height
    )
  }
  if (length(x$datasets) > 1L && length(keys)) {
    plot <- BenchmarkPlot(x, plot_type = "coverage", metrics = keys)
    plot$data$dataset <- unlist(report$datasets, use.names = FALSE)[match(
      plot$data$dataset,
      x$datasets
    )]
    views$coverage <- draw(
      "performance",
      "Dataset coverage",
      plot,
      max(height, 5)
    )
  }
  if (
    length(valid) &&
      any(
        x$metrics_long$metric %in%
          c("runtime_s", "peak_memory_mb") &
          x$metrics_long$usable &
          is.finite(x$metrics_long$input_size) &
          x$metrics_long$input_size > 0
      )
  ) {
    views$scaling <- draw(
      "efficiency",
      "Observed cost and input size",
      BenchmarkPlot(x, plot_type = "scaling")
    )
  }
  if (length(keys) && length(x$results) == 1L) {
    res <- x$results[[1L]]
    type <- benchmark_report_diagnostic(res)
    if (length(type)) {
      plot <- BenchmarkPlot(res, plot_type = type)
      views$domain <- draw("domain", "Task diagnostics", plot, max(height, 4.8))
    }
  }
  if (!length(views) || report$completed < report$attempts) {
    local <- x
    local$runs$reason <- ""
    methods <- unique(local$runs$method)
    plot <- benchmark_run_plot(
      local,
      "failure",
      keys,
      benchmark_collection_palette(methods),
      benchmark_prepare_stat_theme("theme_scop", list())
    )
    views$outcomes <- draw(
      "quality",
      "Execution and evaluation outcomes",
      plot,
      height
    )
  }
  views
}

benchmark_report_diagnostic <- function(x) {
  good <- x$runs$method[
    x$runs$status == "success" &
      x$runs$evaluation_status %in% c("success", "partial")
  ]
  if (!length(good)) {
    return(NULL)
  }
  mt <- x$metrics
  available <- mt$method %in% good & benchmark_metric_observed(mt)
  keys <- mt$metric[available]
  evidence <- function(name) {
    z <- x$artifacts[[name]]
    is.data.frame(z) && any(z$method %in% good)
  }
  scenario <- x$provenance$evaluation_policy$scenario
  switch(
    x$task,
    annotation = if (evidence("calibration")) "calibration",
    integration = if (any(available & mt$category == "batch")) "batch_mixing",
    spatial_domain = if (evidence("components")) "fragmentation",
    grn = if (evidence("curves") && "AUPRC" %in% keys) "pr",
    ccc = if ("F1" %in% keys) "recovery",
    cnv = if (evidence("state_rates")) "segments",
    atac = if (identical(scenario, "peak_calling") && "F1" %in% keys) "peaks"
  )
}

benchmark_report_body <- function(report) {
  escape <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    gsub('"', "&quot;", x, fixed = TRUE)
  }
  join <- function(x, f) paste(vapply(x, f, character(1)), collapse = "")
  title <- function(x) {
    tools::toTitleCase(gsub("_", " ", escape(x), fixed = TRUE))
  }
  sections <- c(
    overview = "Overview",
    design = "Study design",
    performance = "Performance",
    comparison = "Statistical comparison",
    efficiency = "Efficiency",
    domain = "Task evidence",
    quality = "Quality control",
    reproducibility = "Reproducibility",
    export = "Downloads"
  )
  task <- switch(
    report$task,
    grn = "Gene regulatory networks",
    ccc = "Cell communication",
    cnv = "Copy number variation",
    atac = "Chromatin accessibility",
    title(report$task)
  )
  filters <- join(c("method", "dataset", "metric"), function(k) {
    values <- escape(unlist(report[[paste0(k, "s")]]))
    paste0(
      '<label>',
      title(k),
      ' <select id="filter-',
      k,
      '" name="',
      k,
      '"><option value="">All ',
      k,
      's</option>',
      join(values, function(v) {
        paste0('<option value="', v, '">', v, '</option>')
      }),
      '</select></label>'
    )
  })
  render_table <- function(id) {
    tab <- report$tables[[id]]
    rows <- tab$rows
    heads <- join(names(rows), function(k) {
      paste0(
        '<th scope="col" title="',
        escape(k),
        '"><button>',
        title(k),
        '</button></th>'
      )
    })
    format_num <- function(v) {
      out <- rep(NA_character_, length(v))
      fin <- is.finite(v)
      if (!any(fin)) {
        return(out)
      }
      fv <- v[fin]
      is_int <- abs(fv - round(fv)) < 1e-9 & abs(fv) < 1e12
      res <- character(length(fv))
      res[is_int] <- formatC(round(fv[is_int]), format = "f", digits = 0L)
      dec <- !is_int
      if (any(dec)) {
        dv <- fv[dec]
        small <- abs(dv) > 0 & abs(dv) < 0.001
        dres <- character(length(dv))
        if (any(small)) {
          dres[small] <- formatC(dv[small], format = "g", digits = 3L)
        }
        if (any(!small)) {
          dres[!small] <- sub(
            "\\.?0+$",
            "",
            formatC(round(dv[!small], 3L), format = "f", digits = 3L)
          )
        }
        res[dec] <- dres
      }
      out[fin] <- res
      out
    }
    cells <- lapply(rows, function(v) {
      text <- if (is.numeric(v)) {
        format_num(v)
      } else {
        as.character(v)
      }
      text[is.na(text) | !nzchar(text)] <- "\u2014"
      paste0("<td>", escape(text), "</td>")
    })
    body <- paste0(
      "<tr>",
      do.call(paste0, unname(cells)),
      "</tr>",
      collapse = ""
    )
    paste0(
      '<article id="table-',
      id,
      '"><div class="tablebar"><h3>',
      escape(tab$title),
      '</h3><input type="search" placeholder="Search rows" aria-label="Search ',
      escape(tab$title),
      '"><button>CSV \u2193</button></div><p class="scope"></p><div class="scroller" tabindex="0">',
      '<table><thead><tr>',
      heads,
      '</tr></thead><tbody>',
      body,
      '</tbody></table></div><div class="pager"><span aria-live="polite"></span>',
      '<button>Previous</button><button>Next</button></div></article>'
    )
  }
  render_figure <- function(id) {
    fig <- report$figures[[id]]
    paste0(
      '<figure><img alt="',
      escape(fig$title),
      '" src="data:image/png;base64,',
      fig$png,
      '"><figcaption>',
      escape(fig$title),
      ' \u00b7 Full comparison <a download="scop-',
      id,
      '.png" href="data:image/png;base64,',
      fig$png,
      '">PNG \u2193</a></figcaption></figure>'
    )
  }
  details <- function(label, x) {
    paste0(
      "<details><summary>",
      label,
      "</summary><pre>",
      escape(jsonlite::prettify(benchmark_report_json(x))),
      "</pre></details>"
    )
  }
  content <- join(names(sections), function(id) {
    keys <- function(x) names(Filter(function(y) identical(y$section, id), x))
    extra <- switch(
      id,
      overview = "<p>Filters select table rows. Figures and statistical estimates retain their original scope.</p>",
      design = "<p>Check the source, partition sizes and evidence limitations before comparing methods.</p>",
      comparison = if (report$kind == "Tuning") {
        "<p>Validation data selected each candidate. Held-out test scores compare the default and selected settings.</p>"
      } else {
        paste0(
          "<p>Paired effects use the utility of method 1 minus method 2. Positive effects favor method 1. Target metrics use negative absolute error.</p>",
          details("Statistical settings", report$settings$statistics)
        )
      },
      efficiency = "<p>Missing measurements are shown as a dash. Compare costs within the same measurement scope.</p>",
      quality = "<p>Inspect incomplete runs and missing scores. Raw error messages remain in the source result.</p>",
      reproducibility = paste0(
        "<p>Private inputs and omitted arguments are required for a full rerun.</p>",
        details("Recorded settings and environment", report$settings),
        '<button data-json="settings">Settings JSON \u2193</button>'
      ),
      export = paste0(
        '<p>CSV downloads follow the current filters. JSON contains the original tables.</p>',
        '<div class="actions"><button data-json="tables">All tables JSON \u2193</button>',
        '<button data-json="settings">Settings JSON \u2193</button></div>'
      ),
      ""
    )
    items <- paste0(
      join(keys(report$figures), render_figure),
      join(keys(report$tables), render_table)
    )
    paste0(
      '<section id="',
      id,
      '"><h2>',
      sections[[id]],
      '</h2>',
      extra,
      if (nzchar(items)) {
        items
      } else {
        "<p>No eligible measurements in this section.</p>"
      },
      "</section>"
    )
  })
  paste0(
    '<nav aria-label="Contents"><strong>scop</strong>',
    join(names(sections), function(id) {
      paste0('<a href="#', id, '">', sections[[id]], '</a>')
    }),
    '</nav><main><header>',
    escape(report$kind),
    ' \u00b7 Offline report<h1>',
    task,
    '</h1>',
    length(report$datasets),
    if (length(report$datasets) == 1L) " dataset" else " datasets",
    ' \u00b7 ',
    length(report$methods),
    if (length(report$methods) == 1L) " method" else " methods",
    ' \u00b7 ',
    length(report$metrics),
    if (length(report$metrics) == 1L) " metric" else " metrics",
    ' \u00b7 ',
    report$completed,
    ' / ',
    report$attempts,
    if (report$kind == "Tuning") " successful trial" else " complete run",
    if (report$attempts == 1L) "" else "s",
    '</header><form class="filters">',
    filters,
    '<button type="reset" class="reset">Reset</button></form>',
    content,
    '</main>'
  )
}

benchmark_report_html <- function(report) {
  css <- r"(
body{margin:0;color:#193442;background:#f4f7f8;font:15px/1.55 system-ui,sans-serif}
main{max-width:1150px;margin:auto;padding:2vw}nav,.filters,.tablebar,.pager,.actions{display:flex;align-items:center;gap:.7rem;flex-wrap:wrap}
nav,header{background:#153b48;color:white;padding:1.3rem}nav a{color:#dcf9f1;font-size:.85rem}nav strong{font-size:1.4rem;margin-right:1rem}
header{border-radius:12px;padding:2rem}h1{font-size:2rem;margin:.4rem 0}h2{color:#12685d}h3,.pager span{margin-right:auto}
section,article,figure{margin:1.5rem 0}article,figure,details,.filters{padding:1rem;background:white;border:1px solid #d9e3e8;border-radius:10px}
.filters{position:sticky;top:0;z-index:1}input,select,button{font:inherit;border:1px solid #bed1da;background:white;padding:.35rem .6rem;border-radius:6px;max-width:100%}
button,summary{cursor:pointer}button:hover,a{color:#006d60}nav a:hover,nav a[aria-current]{color:white;text-decoration-thickness:3px}
button:disabled{opacity:.5}img{width:100%;height:auto}pre,.scroller{overflow:auto}table{border-collapse:collapse;width:100%;font-size:.87rem;font-variant-numeric:tabular-nums}
td,th{padding:.48rem .7rem;white-space:nowrap;text-align:left;border-bottom:1px solid #e0e8ed}tr:nth-child(even){background:#f5f9fa}
th button{border:none;background:transparent;font-weight:bold;padding:0}th[aria-sort=ascending]:after{content:" \2191"}th[aria-sort=descending]:after{content:" \2193"}
.pager{margin-top:.7rem}.scope,figcaption{color:#456477}section{scroll-margin-top:6rem}label{max-width:100%}h3,summary{overflow-wrap:anywhere}
@media(max-width:720px){.filters{position:static}section{scroll-margin-top:0}header{padding:1rem}nav{gap:.5rem}}
)"
  js <- r"---(
const report=JSON.parse(document.querySelector('#measurements').textContent);
const filters=document.querySelector('.filters'), controls=[...filters.querySelectorAll('select')];
function download(name,value,type){
  const a=document.createElement('a');
  a.download='scop-'+name;
  a.href=URL.createObjectURL(new Blob([value],{type}));
  a.click();
  setTimeout(()=>URL.revokeObjectURL(a.href),30000);
}
function csv(v){
  if(v==null)return '';
  if(typeof v==='boolean')return v?'TRUE':'FALSE';
  if(typeof v==='number')return String(v);
  const text=/^[\s\uFEFF]*[=+@-]|^[\t\r\n]/u.test(v)?"'"+v:String(v);
  return '"'+text.replaceAll('"','""')+'"';
}
for(const b of document.querySelectorAll('[data-json]')){
  const key=b.dataset.json;
  b.onclick=()=>download(key+'.json',JSON.stringify(report[key],null,2),'application/json');
}
const refresh=[];
for(const [id,tab] of Object.entries(report.tables)){
  const card=document.getElementById('table-'+id), body=card.querySelector('tbody');
  const search=card.querySelector('input'), save=card.querySelector('.tablebar button');
  const [prev,next]=card.querySelectorAll('.pager button'), heads=[...card.querySelectorAll('th')];
  const columns=heads.map(h=>h.title), nodes=[...body.rows], rows=tab.rows;
  let page=0, current=[], key='', direction=1;
  function draw(){
    const start=10*page;
    body.replaceChildren(...current.slice(start,start+10).map(i=>nodes[i]));
    if(!current.length){
      const td=body.insertRow().insertCell();
      td.className='empty';td.colSpan=columns.length;td.textContent='No matching rows.';
    }
    card.querySelector('.pager span').textContent=current.length?(start+1)+'\u2013'+Math.min(start+10,current.length)+' of '+current.length:'0 rows';
    prev.disabled=!page;next.disabled=start+10>=current.length;save.disabled=!current.length;
  }
  function filter(){
    page=0;
    const query=search.value.trim().toLowerCase(), ignored=[];
    current=rows.map((_,i)=>i);
    for(const {name,value} of controls){
      if(!value)continue;
      const fields=name==='method'?['method','method_1','method_2']:[name];
      if(!fields.some(k=>columns.includes(k))){ignored.push(name);continue;}
      current=current.filter(i=>fields.some(k=>rows[i][k]===value));
    }
    if(query)current=current.filter(i=>columns.some(k=>String(rows[i][k]??'').toLowerCase().includes(query)));
    if(key)current.sort((i,j)=>{
      const a=rows[i][key],b=rows[j][key];
      if(a==null||b==null)return (a==null)-(b==null);
      return direction*(typeof a==='number'&&typeof b==='number'?a-b:String(a).localeCompare(String(b),'en',{numeric:true}));
    });
    card.querySelector('.scope').textContent=ignored.length?'Full scope retained for '+ignored.join(', ')+'.':'';
    draw();
  }
  for(const h of heads)h.querySelector('button').onclick=()=>{
    direction=key===h.title?-direction:1;key=h.title;
    for(const col of heads)col.setAttribute('aria-sort',col!==h?'none':direction===1?'ascending':'descending');
    filter();
  };
  save.onclick=()=>download(id+'.csv','\uFEFF'+[columns,...current.map(i=>columns.map(k=>rows[i][k]))].map(row=>row.map(csv).join(',')).join('\r\n')+'\r\n','text/csv;charset=utf-8');
  prev.onclick=()=>{page--;draw()};next.onclick=()=>{page++;draw()};
  search.oninput=filter;refresh.push(filter);filter();
}
filters.onchange=()=>refresh.forEach(f=>f());
filters.onreset=()=>{document.querySelectorAll('input').forEach(x=>x.value='');setTimeout(filters.onchange,0)};
window.onscroll=()=>{
  const links=[...document.querySelectorAll('nav a')];
  const active=links.filter(a=>document.querySelector(a.hash).getBoundingClientRect().top<=180).pop()||links[0];
  for(const a of links)if(a===active)a.setAttribute('aria-current','location');else a.removeAttribute('aria-current');
};
window.onscroll();
)---"
  signature <- function(text) {
    gsub(
      "[[:space:]]",
      "",
      jsonlite::base64_enc(digest::digest(
        enc2utf8(text),
        algo = "sha256",
        serialize = FALSE,
        raw = TRUE
      ))
    )
  }
  data <- gsub("<", "\\u003c", benchmark_report_json(report), fixed = TRUE)
  paste0(
    '<!doctype html><html lang="en"><head><meta charset="utf-8">',
    '<meta name="viewport" content="width=device-width,initial-scale=1">',
    '<meta http-equiv="Content-Security-Policy" content="default-src \'none\'; base-uri \'none\'; form-action \'none\'; ',
    'img-src data:; style-src \'sha256-',
    signature(css),
    '\'; script-src \'sha256-',
    signature(js),
    '\'">',
    '<title>scop | Benchmark report</title><style>',
    css,
    '</style></head><body>',
    benchmark_report_body(report),
    '<script type="application/json" id="measurements">',
    data,
    '</script><script>',
    js,
    '</script></body></html>'
  )
}
