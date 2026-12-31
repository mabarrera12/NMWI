#!/usr/bin/env python
"""
classify_blocks.py

Low-memory replacement for `qiime feature-classifier classify-sklearn`.

It runs QIIME 2's own classify_sklearn code (read orientation, batches,
confidence rule), but scores the reads against the classifier one block of
taxa at a time, using the blocks made by convert_classifier_to_blocks.py.

  python classify_blocks.py \
      --blocks silva_blocks \
      --reads SAMPLE/3_SAMPLE_rep-seqs_single.qza \
      --out SAMPLE/5_SAMPLE_taxonomy_single.qza
"""
import argparse
import json
import os
import resource
import sys

import joblib
import numpy as np
from scipy.special import logsumexp
from qiime2 import Artifact
from q2_types.feature_data import DNAFASTAFormat
from q2_feature_classifier.classifier import classify_sklearn


class BlockClassifier:
    """Acts like the classifier pipeline, but loads one block at a time."""

    def __init__(self, folder):
        with open(os.path.join(folder, "blocks.json")) as fh:
            self.meta = json.load(fh)
        self.folder = folder
        self.feat_ext = joblib.load(os.path.join(folder, "feat_ext.joblib"))
        self.classes_ = np.load(os.path.join(folder, "classes.npy"))
        self.class_log_prior_ = np.load(os.path.join(folder, "class_log_prior.npy"))
        if len(self.classes_) != self.meta["n_classes"]:
            sys.exit("ERROR: classes.npy does not match blocks.json")

    def _joint_log_likelihood(self, X):
        Xv = self.feat_ext.transform(X)                 # same k-mer step
        scores = np.empty((Xv.shape[0], len(self.classes_)))
        for b in self.meta["blocks"]:
            Wb = np.load(os.path.join(self.folder, b["file"]))
            if Wb.shape != (b["end"] - b["start"], self.meta["n_features"]):
                sys.exit(f"ERROR: {b['file']} has the wrong shape")
            scores[:, b["start"]:b["end"]] = Xv @ Wb.T  # same math, one block
            del Wb
        return scores + self.class_log_prior_

    def predict_proba(self, X):
        # same formula as scikit-learn predict_proba
        jll = self._joint_log_likelihood(X)
        return np.exp(jll - np.atleast_2d(logsumexp(jll, axis=1)).T)

    def predict(self, X):
        return self.classes_[np.argmax(self._joint_log_likelihood(X), axis=1)]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--blocks", required=True, help="folder from convert_classifier_to_blocks.py")
    p.add_argument("--reads", required=True, help="rep-seqs .qza (FeatureData[Sequence])")
    p.add_argument("--out", required=True, help="output taxonomy .qza")
    args = p.parse_args()

    if os.path.exists(args.out):
        sys.exit(f"ERROR: {args.out} already exists")

    classifier = BlockClassifier(args.blocks)
    reads = Artifact.load(args.reads).view(DNAFASTAFormat)

    # QIIME 2's own function, with the same defaults as classify-sklearn
    taxonomy = classify_sklearn(reads=reads, classifier=classifier,
                                reads_per_batch="auto", n_jobs=1,
                                confidence=0.7, read_orientation="auto")

    Artifact.import_data("FeatureData[Taxonomy]", taxonomy).save(args.out)
    # ru_maxrss is in bytes on macOS and in kilobytes on Linux
    unit = 1024 ** 3 if sys.platform == "darwin" else 1024 ** 2
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / unit
    print(f"Saved {args.out} ({len(taxonomy)} sequences, peak RAM {peak:.2f} GB)")


if __name__ == "__main__":
    main()