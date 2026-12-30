from pathlib import Path


def SCENICRankingGenes(ranking_db):
    """Return gene columns from a cisTarget feather ranking database."""
    import pyarrow.feather as feather
    import pyarrow.ipc as ipc

    ranking_db = str(Path(ranking_db).expanduser())
    try:
        with ipc.open_file(ranking_db) as reader:
            return list(reader.schema.names)
    except Exception:
        table = feather.read_table(ranking_db, memory_map=True)
        return list(table.schema.names)
