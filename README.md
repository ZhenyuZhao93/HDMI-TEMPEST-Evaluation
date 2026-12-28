# HDMI TEMPEST image evaluation

This repository contains the images, scoring code and reference results for **Table IV** and **Supplementary Section S-I** of *Display-Pixel-Harmonic-Guided Receiver-Range Selection for TEMPEST Evaluation of IoT Display Links: An HDMI-Based Case Study with a Compact Passive RF Front End*.

The evaluation covers eight registered images of a fixed test pattern, one for each combination of two antennas and four carriers. It measures full-image fidelity (PSNR and SSIM) and reference-assisted character error rate (CER) at 11 known positions per image.

## Reproduce the scores

Use a writable copy of the repository. The Python programs regenerate the result files in `Table_IV/`. The following commands start at the repository root and use the versions tested with Python 3.12.

```sh
python -m pip install -r requirements.txt
cd Table_IV
python verify_metrics.py
python verify_all_targets.py
python calibrate_global.py
```

The first program computes PSNR, SSIM and sensitivity to one-pixel shifts. The second produces intermediate match scores for the annotated locations and blank controls. The third uses those scores to compute the final 11-position results. Use the final output for comparison with Table IV. The intermediate 24-location counts and 0.70 flags belong to an earlier check. The final threshold of 0.50 was selected using the calibration blanks only.

| Carrier (MHz) | Panel IDs | HyperLog 4060 correct | Compact LPDA correct |
| ---: | :---: | ---: | ---: |
| 445.5 | 0, 1 | 9/11 | 7/11 |
| 594.0 | 2, 3 | 7/11 | 8/11 |
| 742.5 | 4, 5 | 3/11 | 3/11 |
| 891.0 | 6, 7 | 9/11 | 10/11 |

Each pair lists the HyperLog 4060 panel first. Panel −1 is the clean reference control and is excluded from the eight test images. The label `Prototype` in `image_metrics.csv` refers to the compact LPDA.

### Compare the outputs

| File in `Table_IV/` | Contents |
| --- | --- |
| [image_metrics.csv](Table_IV/image_metrics.csv) | Full-precision PSNR, SSIM, sensitivity to one-pixel shifts and input file checksums |
| [selected_target_decisions_050.csv](Table_IV/selected_target_decisions_050.csv) | Individual decisions at the 11 reference locations |
| [character_error_rates.csv](Table_IV/character_error_rates.csv) | Edit counts and CER |
| [global_calibrated_cer.csv](Table_IV/global_calibrated_cer.csv) | Counts of correct, incorrect and unresolved targets |
| [global_calibration.json](Table_IV/global_calibration.json) | Threshold and calibration summary |
| [selected_blank_partition_050.csv](Table_IV/selected_blank_partition_050.csv) | Calibration and validation assignments |

### Check the supplementary tables separately

From the repository root, run the following command with Node.js. No additional packages are required.

```sh
node verify_scores.js
```

This script uses the eight rows of Table S-I(b) embedded in the script. It checks the correct counts and CERs, reconstructs Tables S-I(c) and S-I(d), and calculates the results after excluding each position in turn. Compare the output with [descriptive_checks.json](descriptive_checks.json). H denotes the HyperLog 4060 and C denotes the compact LPDA. The paired differences are C minus H. This check uses only the tabulated data.

## Image sources and interpretation

The reference image (`p55_0.png`) and the eight registered panels (`p58_0.png` through `p58_7.png`) come from Figs. 5.18 and 5.21 of Z. Y. Chai’s 2026 B.Eng. thesis at the National University of Singapore. The folder `Table_IV/recognition_assets/` contains the target coordinates, blank regions and distractor templates.

**The bottom 50 rows of each 806 × 499 panel contain historical annotations from the thesis.** The evaluation excludes these rows. For Table IV, use the recomputed scores in `image_metrics.csv`. The scripts score the 806 × 449 image region before the common display contrast adjustment used in Fig. 9.

The reference specifies the positions of nine instances of the same letter and two circled symbols. The 88 decisions describe a controlled recognition task. The archived images support independent verification of the reported scores. They do not establish variation across independent acquisitions. The original acquisition count, frame selection and individual registration parameters are unavailable.
