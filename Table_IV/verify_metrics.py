"""Recompute the two full-reference descriptors from the archived registered image regions."""
from pathlib import Path
import hashlib
import csv

import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter

ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "image_metrics.csv"
LEVEL = 255.0
RADIUS = 5


def grayscale_reference(path):
    rgb = np.asarray(Image.open(path).convert("RGB"), dtype=np.float64)
    return np.floor(rgb @ np.array([0.299, 0.587, 0.114]) + 0.5)


def panel(path):
    rgb = np.array(Image.open(path))
    assert rgb.shape == (499, 806, 3)
    assert np.all(rgb[:, :, 0] == rgb[:, :, 1]) and np.all(rgb[:, :, 1] == rgb[:, :, 2])
    return rgb[:449, :, 0].astype(np.float64)


def local_mean(x):
    return gaussian_filter(x, sigma=1.5, radius=RADIUS)


def metrics(x, y):
    mu_x = local_mean(x)
    mu_y = local_mean(y)
    var_x = local_mean(x * x) - mu_x**2
    var_y = local_mean(y * y) - mu_y**2
    cov = local_mean(x * y) - mu_x * mu_y
    c1 = (0.01 * LEVEL)**2
    c2 = (0.03 * LEVEL)**2
    numerator = (2 * mu_x * mu_y + c1) * (2 * cov + c2)
    denominator = (mu_x**2 + mu_y**2 + c1) * (var_x + var_y + c2)
    ssim = np.mean((numerator / denominator)[RADIUS:-RADIUS, RADIUS:-RADIUS])
    psnr = 10 * np.log10(LEVEL**2 / np.mean((x - y)**2))
    return float(psnr), float(ssim)


def translation_sensitivity(x, y):
    height, width = x.shape
    fixed = x[1:-1, 1:-1]
    values = []
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            moved = y[1 + dy : height - 1 + dy, 1 + dx : width - 1 + dx]
            values.append(metrics(fixed, moved))
    base = np.array(values[4])
    difference = np.abs(np.array(values) - base)
    return tuple(np.max(difference, axis=0))


def main():
    ref_path = ROOT / "p55_0.png"
    ref = grayscale_reference(ref_path)
    assert ref.shape == (449, 806)
    rows = []
    for i in range(8):
        path = ROOT / f"p58_{i}.png"
        y = panel(path)
        psnr, ssim = metrics(ref, y)
        delta_p, delta_s = translation_sensitivity(ref, y)
        rows.append([3 + i//2, ["HyperLog 4060", "Prototype"][i%2], psnr, ssim, delta_p, delta_s, hashlib.sha256(path.read_bytes()).hexdigest()])
    with REPORT.open("w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["harmonic","antenna","PSNR_dB","SSIM","max_abs_P_delta_1px","max_abs_S_delta_1px","source_sha256"])
        w.writerows(rows)
    print(REPORT.read_text())


if __name__ == "__main__":
    main()
