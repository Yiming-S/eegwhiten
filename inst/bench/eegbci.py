"""Run a local cross-language check on PhysioNet EEG Motor Movement/Imagery v1.0.0.

Use a local copy of https://physionet.org/content/eegmmidb/1.0.0/ with
S001/S001R04.edf etc. No data are downloaded. Install eegwhiten first.
Run: python3 inst/bench/eegbci.py /path/to/1.0.0
"""
import argparse
from pathlib import Path
import subprocess
import tempfile

import mne
import numpy as np
import pyriemann
from pyriemann.estimation import Covariances
from pyriemann.tangentspace import TangentSpace


def epochs(root, subject, run):
    key = f"S{subject:03}"
    raw = mne.io.read_raw_edf(root / key / f"{key}R{run:02}.edf", verbose=False)
    events, _ = mne.events_from_annotations(raw, {"T1": 1, "T2": 2}, verbose=False)
    # Use a fixed three-second window, average-referenced at each time point.
    sf = raw.info["sfreq"]
    ep = mne.Epochs(raw, events, tmin=0.5, tmax=3.5 - 1 / sf, baseline=None,
                    picks="eeg", preload=True, verbose=False)
    x = ep.get_data(copy=True)
    assert x.shape[1:] == (64, 480) and len(x) == len(events)
    return x - x.mean(axis=1, keepdims=True), ep.events[:, 2], ep.ch_names


def classify(z, y, n):
    labels = np.unique(y[:n])
    centers = np.stack([z[:n][y[:n] == label].mean(axis=0) for label in labels])
    distances = np.linalg.norm(z[n:, None, :] - centers, axis=-1)
    pred = labels[distances.argmin(axis=1)]
    truth = y[n:]
    assert np.array_equal(labels, np.unique(truth)) and len(labels) == 2
    return pred, np.mean([(pred[truth == c] == c).mean() for c in labels])


def compare(root, subject, folder):
    # Runs 4 and 8 train the model. Run 12 is held out, including its labels.
    runs = [epochs(root, subject, i) for i in (4, 8, 12)]
    assert all(names == runs[0][2] for _, _, names in runs)
    x = np.concatenate([a for a, _, _ in runs])
    y = np.concatenate([b for _, b, _ in runs])
    n = len(y) - len(runs[-1][1])
    x.ravel(order="F").astype("<f8").tofile(folder / "epochs")
    subprocess.run(["Rscript", "--vanilla", str(Path(__file__).with_suffix(".R")),
                    str(folder), *map(str, x.shape), str(n)], check=True)
    r_cov = np.fromfile(folder / "covs", "<f8").reshape((64, 64, len(x)), order="F")
    r_z = np.fromfile(folder / "features", "<f8").reshape((len(x), -1), order="F")
    # Use the same training basis to remove eigenvector sign ambiguity.
    basis = np.fromfile(folder / "basis", "<f8").reshape((64, 63), order="F")
    cov = Covariances(estimator="scm").fit_transform(x)
    np.testing.assert_allclose(cov, r_cov.transpose(2, 0, 1), rtol=1e-9, atol=1e-22)
    proj = basis.T @ cov @ basis
    ts = TangentSpace(metric={"mean": "euclid", "map": "riemann"}).fit(proj[:n])
    z = ts.transform(proj)
    np.testing.assert_allclose(z, r_z, rtol=1e-6, atol=1e-7)
    r_pred, acc = classify(r_z, y, n)
    np.testing.assert_array_equal(r_pred, classify(z, y, n)[0])
    print(f"S{subject:03} train={n} test={len(y)-n} features={z.shape[1]} "
          f"max_abs_diff={np.max(np.abs(z-r_z)):.3g} balanced_accuracy={acc:.4f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--subjects", nargs="+", type=int, default=[1, 2, 3, 4, 5])
    args = parser.parse_args()
    print(f"MNE {mne.__version__}, pyRiemann {pyriemann.__version__}")
    with tempfile.TemporaryDirectory() as tmp:
        for subject_id in args.subjects:
            compare(args.root, subject_id, Path(tmp))
