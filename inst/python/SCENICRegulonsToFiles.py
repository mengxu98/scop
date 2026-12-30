def _scenic_motif_logo(regulon):
    base_url = "http://motifcollections.aertslab.org/v10nr_clust/logos/"
    for elem in regulon.context:
        elem = str(elem)
        if elem.endswith(".png"):
            return base_url + elem
    return ""


def SCENICRegulonsToFiles(regulon_file, gmt_file, txt_file, min_regulon_size=10):
    """Convert SCENIC ctx output to GMT and tab-delimited regulon files."""
    from . import _scenic_backend_name

    import importlib

    load_signatures = importlib.import_module(
        _scenic_backend_name() + ".cli.utils"
    ).load_signatures

    regulons = load_signatures(str(regulon_file))
    min_regulon_size = int(min_regulon_size)
    with open(gmt_file, "w") as gmt_out, open(txt_file, "w") as txt_out:
        for regulon in regulons:
            if len(regulon.genes) < min_regulon_size:
                continue
            motif = _scenic_motif_logo(regulon)
            tf = "%s(%sg)" % (regulon.transcription_factor, len(regulon.genes))
            genes = [str(x) for x in regulon.genes]
            gmt_out.write("%s\t%s\t%s\n" % (tf, motif, "\t".join(genes)))
            txt_out.write("%s\t%s\t%s\n" % (tf, motif, ",".join(genes)))

    return {
        "gmt_file": str(gmt_file),
        "txt_file": str(txt_file),
    }
