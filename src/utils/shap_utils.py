"""Small pickle-safe callables used by Phase 3 SHAP artifacts."""

from __future__ import annotations

import numpy as np
import pandas as pd


class TopFeaturePredictor:
    """Vary a top-feature subset while holding omitted model inputs at a baseline."""

    def __init__(self, model, all_features, top_features, baseline):
        self.model = model
        self.all_features = list(all_features)
        self.top_features = list(top_features)
        self.baseline = pd.Series(baseline).reindex(self.all_features).fillna(0.0)

    def __call__(self, values):
        frame = pd.DataFrame(
            np.tile(self.baseline.to_numpy(), (len(values), 1)), columns=self.all_features
        )
        frame.loc[:, self.top_features] = np.asarray(values)
        return self.model.predict_proba(frame)[:, 1]
