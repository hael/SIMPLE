# How to sort 2D class averages with the class-average CNN

`scripts/sscnn/` holds a convolutional network that sorts 2D class averages into three groups:

- **junk**: ice, carbon edges, ethane, aggregates, empty classes;
- **secondary structure present**: protein with visible helices or sheets;
- **likely protein**: protein without visible secondary structure.

It is trained only on simulated data. EMDB maps are run through SIMPLE's own particle simulation and `solve2D`, so the truth of every class is known. One script, `scripts/sscnn/sscnn.py`, does everything: the Python environment, the training set, training with cross-validation, prediction on your class averages, and a summary report.

The model and its validation are described in [scripts/sscnn/CNN.md](https://github.com/hael/SIMPLE-Cryo/blob/master/scripts/sscnn/CNN.md), and the simulation in [scripts/sscnn/README.md](https://github.com/hael/SIMPLE-Cryo/blob/master/scripts/sscnn/README.md).

**How well it works:** on held-out proteins, protein against junk is near perfect (AUC 0.995) and secondary structure against likely protein reaches AUC 0.96. Protein-against-junk selections looked good on two real datasets; whether the secondary-structure output carries over to real class averages is still open.

**Grouping into 3D objects (not yet tried on real data):** the network has a second part, the same-object head, that compares the class averages it keeps, groups them into the 3D objects they are projections of, and so estimates how many objects a selection holds (a contaminant, or the same complex with and without a subunit). Model v4 has it. On held-out proteins it tells one object from an unrelated protein well (AUC 0.97) and from the same complex with a part missing poorly (AUC 0.80), and it finds one object in 85% of the selections that hold one. v4 is slightly worse than v3 at the three groups, so v3 stays the model inside SIMPLE: see [Group the kept classes into objects](#group-the-kept-classes-into-objects).

## Requirements

- **SIMPLE**, built. `sscnn.py` uses `--simple`, else `$SIMPLE_PATH`, else the SIMPLE install it sits in, else the repository's `build/`. Only training needs SIMPLE.
- **Python 3.9 or newer.** `sscnn.py` uses the standard library only, and on first use makes its own environment with numpy and PyTorch:
  - location: `~/.cache/simple/sscnn_venv` by default, or `--venv`, or `$SSCNN_VENV`;
  - PyTorch: the CUDA build when `nvidia-smi` finds a GPU, the CPU build otherwise (`--torch`).
- **Internet access:** to PyPI for the environment, and to EMDB and RCSB for training.
- **For training:** a large machine. The full set of 48 entries is 384 SIMPLE runs: about 13 hours on 72 cores (5 entries at once, 14 threads each, about 29 runs an hour), plus about 3 hours of training on one GPU, and about 25 GB of disk. The composition runs of the same-object head add up to 2 runs an entry (about 3 more hours), and the head about doubles the training time.

`make install` copies the scripts to `$SIMPLE_PATH/scripts/sscnn/`. None of them is run by SIMPLE's build or fast gate.

## Predict on your class averages

With a trained model (a `model.pt`, or a model folder from training):

```bash
python3 scripts/sscnn/sscnn.py predict --model-dir MODEL_DIR \
  --stk proj/2_solve2D/cavgs_iter030.mrc --cls proj/2_solve2D/classdoc_ranked.txt
```

- **Input:** the class averages and their `_even` and `_odd` halves, which `solve2D` writes beside them. Any pixel size and box works; the images are resampled to the model's 2 Å and 160 px.
- **`--cls`** takes SIMPLE's class document. It adds each class's population and resolution, and the number of particles in the classes kept.
- **Several stacks:** repeat `--stk` (and `--cls`).
- **A model file elsewhere:** `--model path/to/model.pt`.
- **Output:** written to `MODEL_DIR/predictions/NAME.*`:

  | File | Content |
  | --- | --- |
  | `NAME.tsv` | per class: the three probabilities, the predicted group, population and resolution |
  | `NAME.html` | the class averages grouped by prediction, each captioned with its probability, particles and resolution, with brightness and contrast sliders |
  | `NAME.json` | the record the summary report reads |

The current best model's Fortran weights are in `scripts/sscnn/weights/cavg_cnn_v3.bin` (installed to
`$SIMPLE_PATH/scripts/sscnn/weights/`): model v3, trained on 46 simulated proteins with full variant
coverage. The file is kept out of git for now (`.gitignore`), so a fresh clone lacks it: export it from a `model.pt`
as below, or copy it from a colleague.

## Group the kept classes into objects

A model trained with the same-object head (the default of `train`) adds this to `predict`, with no further option:

- **In the log:** the number of objects among the classes not called junk, the classes in each, and the classes in none.
- **In `NAME.tsv`:** two more columns for every kept class. `object` is its object (1, 2, ... by falling number of classes; 0: in none). `p_same` is its mean probability of being the same object as the other classes of its object; for a class in none, as those of the nearest object.
- **In `NAME.html`:** the kept classes again, by object, and those in no object.
- **`--same-prior`** (after `--` with `sscnn.py predict`; default 0.5) is the prior probability that two kept classes are one object. Most datasets hold one object, so a value above 0.5 is defensible; it gives fewer objects.
- **`--min-group`** (2) is the number of classes a group needs to count as an object.

How it works, and what the cross-validation reports about it, is in [scripts/sscnn/CNN.md](https://github.com/hael/SIMPLE-Cryo/blob/master/scripts/sscnn/CNN.md#same-object). Three things to know before relying on it:

- **It errs towards too many objects.** In cross-validation (model v4) it found one object in 85% of the selections that hold one and two or more in the rest; with 2, 3 and 4 objects the number was right in 67%, 51% and 45%. Read a second object as a question, and try `--same-prior` above 0.5.
- **A missing part is seen less than half the time.** 41% of the pairs of a complex and the same complex without some chains are called one object, against 6% of the pairs of unrelated proteins.
- **It has not been run on real class averages.**
- **It builds no volume.** The classes of an object are those the network takes for views of one thing; that they fit one reconstruction is not checked.
- **It is Python only.** `cavg_cnn_predict` inside SIMPLE gives the three groups, not the objects.

## Predict inside SIMPLE, without Python

SIMPLE runs a trained model itself, in Fortran with the libraries its build already links. Export the model once:

```bash
python3 scripts/sscnn/sscnn.py setup
~/.cache/simple/sscnn_venv/bin/python -I scripts/sscnn/export_fortran.py --model MODEL_DIR/model.pt --out cavg_cnn_weights.bin
```

then, on any project with class averages:

```bash
simple_exec prg=cavg_cnn_predict projfile=proj.simple infile=$SIMPLE_PATH/scripts/sscnn/weights/cavg_cnn_v3.bin nthr=16
```

- **Output:** `cavg_cnn_predictions.txt` in the execution folder, one line per class: `class`, `pop`, `res`, `p_junk`, `p_ss`, `p_likely` and `group` (`junk`, `secondary_structure`, `likely_protein`, or `empty` for a class without particles).
- **Read-only:** the program reads the project's class averages, their `_even` and `_odd` halves and the class populations, and changes nothing in the project. It makes no selection.
- **The three groups only:** the same-object head is not part of the exported weights (`export_fortran.py` leaves it out, and says so).
- **The same numbers as Python:** it prepares the images exactly as `cnn_ss.py predict` does and runs the same network. On three real stacks (205 classes) its probabilities differ from PyTorch's by at most 2 × 10⁻⁷, every group and every empty class agrees, and the table is byte-identical at any thread count.
- **Speed:** 100 class averages of 320 px take about 3 s at 16 threads and 31 s on one.
- **The code:** the network is `src/main/learn/simple_cavg_cnn.f90`, the input preparation `src/main/cavg_quality/simple_cavg_cnn_input.f90`, the program's body `src/main/cavg_quality/simple_cavg_cnn_predict.f90`. Tests: `simple_test_exec test=unit_numerics suite=cavg_cnn` and `suite=cavg_cnn_input`, against a small committed model (`testdata/cavg_cnn/`) whose PyTorch outputs they reproduce.

## Label real class averages

To collect labelled real class averages for training, make a labelling page where the data are:

```bash
python3 scripts/sscnn/label_cavgs.py proj/2_solve2D/proj.simple run/3_cavg_cnn_predict --dataset NAME --out labels.html
```

- **Inputs, in any mix:** a project with class averages (a `.simple` file, such as `solve2D`'s); a
  `cavg_cnn_predictions.txt`; or a folder, searched for those tables (a `cavg_cnn_predict` folder, or a
  `scripts/mic_training_generator.py` output with all its runs).
- **The labels:** secondary structure (helices or sheets visible), likely protein, protein with secondary structure
  unsure, junk, and can't tell.
- **`--blind`** leaves the CNN's calls out, so they cannot sway the labels. Otherwise the classes of a prediction
  table are grouped by the CNN's call.
- **`--dataset`** names the data in the labels. Give runs of the same sample the same name: cross-validation will hold
  out whole datasets.
- **Labelling:** the page is one self-contained HTML file. Copy it anywhere and open it in a browser, without a
  server or Python. Labels are kept in the browser as you go. **Export TSV** writes them, one row per class
  (stack, class, population, resolution, label, the CNN's call, curator, time), and **Import TSV** loads an export
  to continue.
- **Label every class of a run**, not only those the CNN gets wrong, and label some runs blind.
- **Training on the labels:** give the exported TSV to `train`, which adds the labelled classes to the simulated ones:

  ```bash
  python3 scripts/sscnn/sscnn.py train --set SET_DIR --model-dir MODEL_DIR --labels labels.tsv --recollect
  ```

  - `--labels` may be repeated. `--recollect` is needed whenever the labels change.
  - **What is read:** each labelled class from its stack and the stack's `_even` and `_odd` halves, at the path in the TSV. They must still be there: the page holds pictures, not the data.
  - **What is trained on:** classes labelled secondary structure, likely protein or junk. Those labelled protein (secondary structure unsure) or unsure, and unlabelled ones, are left out and counted in the log.
  - **Cross-validation holds out whole datasets** (the `--dataset` name), and `cv_report` gives the real classes' results apart from the simulated ones'. With one dataset the real numbers come from one fold only.
  - **The same-object head does not use them:** which 3D object a real class shows is not known.
  - **Not tried with real labels yet:** the mechanics were tested with made-up labels on two stacks of a `particle_sieving_2` run. Real classes weigh as much as simulated ones, so a few hundred among tens of thousands may change little.
- **From `particle_sieving_2`:** label a project of the run, such as `<run>/seed/<project>.simple` (the seed's `solve2D` class averages) or a round's. Every step's class averages have their halves beside them.
- **One labelling for all frozen rounds:** once the references are frozen, class *k* is the same class in every later round. Label the frozen references (the project of the last round before the first `round_<nn>_cavgs` folder), export, and copy the labels to the frozen rounds' own averages:

  ```bash
  python3 scripts/sscnn/copy_frozen_labels.py labels.tsv --out labels_all.tsv
  ```

  - Give `labels_all.tsv` to `train --labels`. The copies keep the dataset name, so cross-validation holds them out with the references.
  - A round's class of fewer than `--min-pop` (50) particles is not copied. In a run with batches of 1,000 that left 25 to 30 of 73 labelled classes a round.
  - The label is the reference's: a class labelled secondary structure may show none in a round with few particles.
  - Labels of the seed or an earlier round are of other classes; the script stops on them.
  - Do not rotate or shift the copies beforehand: the training already turns, mirrors and shifts every class anew each epoch.

## Train a model

The whole chain in one command:

```bash
python3 scripts/sscnn/sscnn.py all --set SET_DIR --model-dir MODEL_DIR \
  --stk proj/2_solve2D/cavgs_iter030.mrc --cls proj/2_solve2D/classdoc_ranked.txt
```

or step by step:

```bash
python3 scripts/sscnn/sscnn.py setup
python3 scripts/sscnn/sscnn.py build  --set SET_DIR --jobs 4 --nthr 14
python3 scripts/sscnn/sscnn.py train  --set SET_DIR --model-dir MODEL_DIR
python3 scripts/sscnn/sscnn.py report --set SET_DIR --model-dir MODEL_DIR
```

- **`build`** reads `scripts/sscnn/entries.tsv` (or `--entries`). Per entry it:
  - checks EMDB's reported resolution (it must be better than 4.5 Å);
  - downloads both half maps and the fitted model;
  - makes low-passed and phase-randomised versions of the map at 15, 30 and 50 Å, the negatives;
  - makes the composition variant, the map without its smallest chains (at least 15% of the model): a second object of the same complex, for the same-object head. An entry whose model has one chain gets none;
  - simulates particles in up to ten runs with junk added (two of the map, six of the negatives, two of the composition variant), runs `solve2D`, and records the ground truth of every class.

  It is restartable: finished runs are kept, and new entries, or variants missing from an older set, are added on the next run. **A set built without composition runs** (an older set): building it again downloads and prepares every entry's maps again and adds only those runs (`-- --sub-runs 0` to leave them out).
- **`train`** collects the classes into `MODEL_DIR/data` (`--recollect` after the set has grown). It then runs 5-fold cross-validation by protein, so a protein is never in both training and validation, and trains the final model, `MODEL_DIR/model.pt`.
- **The same-object head** is trained with the rest by default. Without composition runs in the set it still trains, on unrelated proteins only. `-- --pair-weight 0` trains the model without it, exactly as before it existed; use it to see whether the head costs the three groups anything.
- **Options of the underlying scripts:** after `--` for one step, or as quoted strings with `all` (`--build-args`, `--train-args`, `--predict-args`). For example:

  ```bash
  python3 scripts/sscnn/sscnn.py train --set SET_DIR --model-dir MODEL_DIR -- --epochs 30
  ```

- **On a remote machine,** run it detached:

  ```bash
  nohup python3 scripts/sscnn/sscnn.py all ... > sscnn.log 2>&1 &
  ```

  Each step also logs to `SET_DIR/build.log` or `MODEL_DIR/cnn.log`.
- **Adding entries:** append them to `entries.tsv` and never reorder it. Find candidates with `scripts/sscnn/emdb_search.py`, which filters by resolution, half maps, a fitted model and molecular weight. EMDB's weight field is often wrong, so check a candidate's deposited model as well.

## Read the reports

| Page | What to look at |
| --- | --- |
| `MODEL_DIR/summary.html` | the set (each entry's status, size, map-model correlation and runs), the training data, the model's settings, the cross-validation and every prediction, with links |
| `MODEL_DIR/cv_report.html` | the confusion matrix, results per fold and per protein, a breakdown by kind of class (map, low-pass and phase-randomised cutoffs by particle SNR, junk by kind), the same-object tables, and galleries of the most confident errors |
| `MODEL_DIR/predictions/NAME.html` | your class averages by predicted group |

- **The per-protein table** is the honest measure of how the model does on a protein it has never seen. Its errors cluster by protein.
- **The same-object tables** (held-out proteins only):
  - pairs of classes from different runs: how well one object is told from unrelated proteins, and from the same complex with a part missing;
  - unrelated pairs called the same, by similarity of size and of noise. Classes of one dataset share a noise level and often a size, so a higher share among similar pairs means too few objects on real data;
  - made-up selections of 1 to 4 held-out objects: how often the number of objects is estimated right, and how well the classes are grouped (adjusted Rand index; 1 is perfect), with the table of true against estimated number.
- **The SNR-band line** in the cross-validation guards against a shortcut: if the secondary-structure AUC within each particle-SNR band falls well below the overall AUC, the network is reading the noise level instead of the structure.

## Limits

- **The secondary-structure label is the simulation's map, not what shows.** A class from the full map counts as secondary structure even when noise or the view hides its helices. The output therefore means "consistent with a full-resolution protein map" more than "helices visible".
- **Simulated junk is five simple kinds.** Lobed multi-domain complexes (an antigen with several nanobodies, for example) can look like the simulated aggregates.
- **Fixed sampling:** 2 Å per pixel in a 320 Å box. Wider particles are cropped.
- **The halves are needed.** Class averages from other software, which has no halves, need a model trained with `--channels avg`.
- **The same-object head is untested on real data.** It learns from 46 proteins and their composition variants, which are cut from the map rather than reconstructed; conformational states are not in the set.
