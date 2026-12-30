def fit_doublets(counts, params):
    import doubletdetection
    import numpy as np

    model = doubletdetection.BoostClassifier(**params).fit(counts)
    labels = np.ma.asarray(model.predict(), dtype=float).filled(np.nan)
    scores = np.ma.asarray(model.doublet_score(), dtype=float).filled(np.nan)
    return labels, scores
