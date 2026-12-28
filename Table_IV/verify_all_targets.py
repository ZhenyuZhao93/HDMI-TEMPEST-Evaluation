"""Reproduce the fixed-location, all-target identification scores from the archived images.

Usage: place this file, recognition_assets/, p55_0.png, and p58_0.png ... p58_7.png
in the same directory and run python verify_all_targets.py. Requires NumPy, Pillow
(>=9.1), and SciPy. Coordinates in CSV files are zero-based, half-open.
"""
import csv
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter


ROOT = Path(__file__).resolve().parent
ASSETS = ROOT / 'recognition_assets'
LABELS = ('α', 'δ', 'θ', 'κ', 'ο', 'ω', '⊗', '⊕')
FREQUENCIES = (445.5, 594.0, 742.5, 891.0)
DISTRACTORS = ('delta', 'theta', 'kappa', 'omicron', 'omega')
THRESHOLD = 0.70
PADDING = 2
MAX_SHIFT = 8


def load_csv(path):
    with path.open(encoding='utf-8', newline='') as file:
        return list(csv.DictReader(file))


def save_csv(path, rows):
    with path.open('w', encoding='utf-8', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def grayscale(path):
    with Image.open(path) as im:
        return np.rint(np.asarray(im.convert('RGB')) @ np.array([0.299, 0.587, 0.114]))[:449]


def canonical_vector(image):
    # Area-average large patches. Small patches are bilinearly resampled, which
    # cannot add native detail. Every candidate and every image follow this rule.
    source = Image.fromarray(np.asarray(image, dtype=np.float32))
    mode = Image.Resampling.BOX if min(image.shape) > 32 else Image.Resampling.BILINEAR
    values = np.asarray(source.resize((32, 32), mode), dtype=float)
    values = gaussian_filter(values, sigma=1)
    values -= values.mean()
    return values.ravel() / max(np.linalg.norm(values), 1e-12)


def reference_mask(ref, box):
    x0, y0, x1, y1 = box
    patch = ref[y0:y1, x0:x1]
    lo, hi = patch.min(), patch.max()
    ink = 255 * np.clip((hi - patch) / max(hi - lo, 1), 0, 1)
    return Image.fromarray(np.rint(ink).astype('uint8'))


def template_matrix(size, alpha, other_sources):
    # One fixed source mask per class across all target and control positions.
    # Only the nominal ROI geometry sets the native size.
    vectors = []
    for mask in [alpha, *other_sources]:
        native = np.asarray(mask.resize(size, Image.Resampling.LANCZOS), dtype=float)
        vectors.append(canonical_vector(np.pad(native, PADDING)))
    return np.array(vectors)


def identify(image, anchor, size, matrix, radius):
    x, y = anchor
    w, h = size
    vectors = []
    shifts = range(-radius, radius+1)
    for dy in shifts:
        for dx in shifts:
            left = x + dx - PADDING
            top = y + dy - PADDING
            if (left < 0 or top < 0 or left+w+2*PADDING > image.shape[1]
                    or top+h+2*PADDING > image.shape[0]):
                continue
            patch = image[top:top + h + 2*PADDING, left:left + w + 2*PADDING]
            assert patch.shape == (h + 2*PADDING, w + 2*PADDING)
            vectors.append(canonical_vector(patch))
    scores = np.max(np.abs(np.einsum('ij,kj->ik', matrix, np.array(vectors), optimize=False)), axis=1)
    best = int(np.argmax(scores))
    label = LABELS[best] if scores[best] >= THRESHOLD else 'unresolved'
    return label, LABELS[best], float(scores[best])


def main():
    ref = grayscale(ROOT / 'p55_0.png')
    panels = [grayscale(ROOT / f'p58_{i}.png') for i in range(8)]
    assert all(a.shape == (449, 806) for a in [ref, *panels])
    targets = load_csv(ASSETS / 'targets.csv')
    for row in targets:
        for key in ('x0', 'x1', 'y0', 'y1'):
            row[key] = int(row[key])
    def nominal_box(row):
        return tuple(row[k] for k in ('x0', 'y0', 'x1', 'y1'))
    assert [row['expected'] for row in targets] == ['α']*22 + ['⊗','⊕']
    alpha = reference_mask(ref, nominal_box(targets[0]))
    others = [Image.open(ASSETS / f'{name}.png').convert('L') for name in DISTRACTORS]
    others.extend(reference_mask(ref, nominal_box(r)) for r in targets[-2:])
    sizes = {(r['x1']-r['x0'], r['y1']-r['y0']) for r in targets}
    matrices = {s: template_matrix(s, alpha, others) for s in sizes}
    centers = np.array([((r['x0']+r['x1'])/2,(r['y0']+r['y1'])/2) for r in targets])
    for i,r in enumerate(targets):
        w,h = r['x1']-r['x0'],r['y1']-r['y0']
        distances = np.linalg.norm(centers-centers[i],axis=1)
        distances[i]=np.inf
        r['radius'] = min(MAX_SHIFT, min(w,h)//2, int(np.floor(distances.min()/2)))
    decisions = []
    summaries = []
    sensitivity = []
    for i, image in enumerate([ref, *panels], start=-1):
        antenna = 'Clean reference' if i == -1 else ('HyperLog 4060','Compact')[i%2]
        frequency = '' if i == -1 else FREQUENCIES[i//2]
        accepted = []
        counts = {label: 0 for label in ('abs_zncc_065', 'abs_zncc_070', 'abs_zncc_075', 'radius2_070','fixed_origin_070')}
        for r in targets:
            size = (r['x1']-r['x0'], r['y1']-r['y0'])
            label, best, peak = identify(image, (r['x0'],r['y0']), size, matrices[size],r['radius'])
            correct = (label == r['expected'])
            accepted.append(correct)
            for threshold, key in [(0.65,'abs_zncc_065'),(.70,'abs_zncc_070'),(.75,'abs_zncc_075')]:
                counts[key] += int(peak >= threshold and best == r['expected'])
            r2, _, _ = identify(image,(r['x0'],r['y0']),size,matrices[size],2)
            counts['radius2_070'] += int(r2==r['expected'])
            fixed, _, _ = identify(image,(r['x0'],r['y0']),size,matrices[size],0)
            counts['fixed_origin_070'] += int(fixed==r['expected'])
            decisions.append(dict(panel=i, antenna=antenna, carrier_MHz=frequency,
                                  target=r['target_id'],radius=r['radius'], expected=r['expected'], output=label,
                                  best_class=best, abs_ZNCC=round(peak, 9), correct=int(correct)))
        sensitivity.append(dict(panel=i, antenna=antenna, carrier_MHz=frequency, **counts))
        n = sum(accepted)
        summaries.append(dict(panel=i, antenna=antenna, carrier_MHz=frequency,
                              upper_alpha_correct=sum(accepted[:7]),
                              strip_alpha_correct=sum(accepted[7:22]),
                              graphic_symbols_correct=sum(accepted[22:]),
                              alphabetic_correct=sum(accepted[:22]),
                              all_correct=n, reference_targets=len(targets),
                              percent_correct=round(100*n/len(targets), 3),
                              error_percent=round(100*(len(targets)-n)/len(targets), 1)))
    audit = ROOT / 'audit_070'
    audit.mkdir(exist_ok=True)
    save_csv(audit / 'all_target_sensitivity.csv', sensitivity)
    save_csv(ROOT / 'all_target_decisions.csv', decisions)
    save_csv(audit / 'all_target_scores.csv', summaries)

    blank_rows = []
    for sample in load_csv(ASSETS / 'blank_regions.csv'):
        w,h,x,y = [int(sample[k]) for k in ('w','h','x0','y0')]
        # Verify that even the most shifted and padded control windows are
        # homogeneous in the original displayed pattern.
        radius = int(sample['radius'])
        ext = PADDING + radius
        assert np.min(ref[y-ext:y+h+ext, x-ext:x+w+ext]) >= 253
        for i, panel in enumerate(panels):
            label, best, peak = identify(panel, (x,y), (w,h), matrices[(w,h)],radius)
            blank_rows.append(dict(panel=i, width=w, height=h, radius=radius,blank_id=sample['blank_id'],
                                   x0=x,y0=y,output=label,best_class=best,
                                   abs_ZNCC=round(peak,9)))
    save_csv(ROOT / 'all_target_blank_controls.csv', blank_rows)
    for r in summaries:
        print(r['antenna'],r['carrier_MHz'],f"{r['all_correct']}/24")
    print('Blank-site acceptances:', sum(r['output']!='unresolved' for r in blank_rows),
          '/', len(blank_rows))


if __name__ == '__main__':
    main()
