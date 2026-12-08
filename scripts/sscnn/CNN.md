# The class-average CNN

A convolutional network that sorts 2D class averages into three groups:

- **junk**;
- **secondary structure present**;
- **likely protein**: protein without visible secondary structure.

It is trained only on simulated class averages from `sscnn.py build`: EMDB maps run through SIMPLE's own particle simulation and solve2D, so every particle of every class is known.

It can also group the classes it keeps into the 3D objects they are projections of, and so estimate how many objects a selection holds: the same-object head, described under [Same object](#same-object). Model v4 (2026-11-26) is the first trained with that head; its cross-validation is under [Results](#results). It has not been run on real class averages.

**Inside SIMPLE:** `simple_exec prg=cavg_cnn_predict` runs a trained model in Fortran (export it with `export_fortran.py`), with the same probabilities as `cnn_ss.py predict`; see [doc/how2s/how2train_cavg_cnn.md](../../doc/how2s/how2train_cavg_cnn.md).

**Status (2026-11-20):** trained on 46 EMDB entries (15,360 simulated classes) with 5-fold cross-validation by protein; see [Results](#results). Protein-against-junk selection has been judged good by eye on two real datasets; whether the secondary-structure output carries over to real data is open.

**Status of the same-object head (2026-11-26):** code only. The set needs its composition runs built (`sscnn.py build` on the existing set adds them) and a model trained before anything can be said about how well it works.

```text
 simulated set (sscnn.py build)                   real data
 runs/<id>_r1, <id>_r2,                           cavgs_iterNNN.mrc,
 runs/<id>_lp<L>_r1, <id>_pr<L>_r1                its _even and _odd halves
            │                                               │
            ▼                                               ▼
 cnn_data.py                                      cnn_ss.py predict
   every class: average, even, odd                  resampled to 2 Å, 160 px
   label from its particles and the run's map       normalised the same way
   → x.npy, meta.tsv, info.json                             │
            │                                               │
            ▼                                               │
 cnn_ss.py train                                            │
   5-fold cross-validation by protein → cv_report.html      │
   final model on every class         → model.pt ───────────┤
                                                            ▼
                                              preds.tsv, preds.html
                                              (and agreement with labels.json)
```

## Groups and labels

`cnn_data.py` labels every class of every run:

| Group | Rule |
| --- | --- |
| junk | more than half the class's particles are junk |
| secondary structure | otherwise, the run used the full map (`<id>_r<k>`) or its composition variant (`<id>_sub_r<k>`: the map without its smallest chains) |
| likely protein | otherwise, the run used a low-passed (`<id>_lp<L>_r1`) or phase-randomised (`<id>_pr<L>_r1`) map |

**Protein fraction:** each class's share of protein particles. It's exact: the run records which particles are junk.

**The secondary-structure label is an assumption.** It comes from the run's map, not from what shows in the class:
- a full-map class is labelled secondary structure even when its helices don't show (low SNR, or helices along the beam);
- a low-passed class is never labelled secondary structure.

**Phase-randomised runs count as low-passed.** Their map is low-passed at L before the phases finer than L are randomised. The fine texture they carry is not secondary structure, which is why they are in the set: they teach the network that fine detail alone isn't enough.

**Visibility numbers** (the helix and strand visibility at 12–6 Å from `sim_truth.py`) are kept beside every class. They are used to find classes whose label is probably wrong, and they can become a measured label later (see [Limits](#limits-and-next-steps)).

**Mixed classes** take the label of their majority. The protein output still learns their protein fraction.

**Object:** every class also records the 3D object its run's particles are projections of, for the same-object head: the entry, or `<id>_sub` for the entry's composition variant. The low-passed and phase-randomised runs are the entry's object: the same particle at lower resolution.

## Input

**Three channels:** the class average and its even and odd halves.
- The halves carry the noise: detail present in both is signal, detail in one only is noise.
- `--channels avg` trains on the average alone, for class averages from software that doesn't write halves.

**Sampling:** 2 Å per pixel, 160 px (a 320 Å box), the simulated set's sampling. Nyquist is 4 Å. Helices are about 10 Å apart, so they are well sampled. Strands are 4.8 Å apart, close to Nyquist, so sheets show mainly as slabs.

**Normalisation:** each channel has the average's mean (inside the inscribed circle) subtracted and is divided by the average's standard deviation. All three channels use the average's numbers, so the halves' extra noise stays visible relative to the average.

**Real data:** `predict` resamples to 2 Å in Fourier space, then crops or pads to 160 px at the centre. Particles wider than 320 Å are cut off.

## Architecture

```text
 3 × 160 × 160   average, even, odd
       │
 stem: 3×3 conv, GroupNorm, ReLU                          32 × 160²   2 Å/px
       │
 stage 1 ┐                                                64 × 80²    4 Å/px
 stage 2 │  residual block:                              128 × 40²    8 Å/px
 stage 3 │   3×3 conv stride 2 ─ GN ─ ReLU ─ 3×3 conv ─ GN 128 × 20²   16 Å/px
 stage 4 │   + 1×1 conv stride 2 ─ GN on the skip         256 × 10²   32 Å/px
 stage 5 ┘   ─ ReLU                                       256 × 5²    64 Å/px
       │
 global average pool                                      256
       │
 dropout 0.3, linear                                      2 logits: protein; secondary structure given protein
```

| Layer | Output | Pixel | Receptive field |
| --- | --- | --- | --- |
| input | 3 × 160 × 160 | 2 Å | — |
| stem | 32 × 160 × 160 | 2 Å | 6 Å |
| stage 1 | 64 × 80 × 80 | 4 Å | 18 Å |
| stage 2 | 128 × 40 × 40 | 8 Å | 42 Å |
| stage 3 | 128 × 20 × 20 | 16 Å | 90 Å |
| stage 4 | 256 × 10 × 10 | 32 Å | 186 Å |
| stage 5 | 256 × 5 × 5 | 64 Å | 378 Å |
| pool, linear | 2 | — | whole box |

**Size:** 2.77 M weights at the default width (`--width 32`: the stem's channels; the stages scale with it).

**Design reasons:**
- **Full-resolution first layer:** 4–10 Å detail is seen before anything is downsampled.
- **Receptive field:** by stage 2 a unit sees 42 Å, a few helices side by side; by stage 5 it sees the whole box.
- **Global pooling:** the answer doesn't depend on where in the box things sit.
- **GroupNorm rather than BatchNorm:** no statistics are carried over from simulated to real data, and it behaves the same at every batch size.

## Outputs

| Output | Meaning | Target | Trained on |
| --- | --- | --- | --- |
| P(protein) | the class is protein | the class's protein fraction (soft) | every class |
| P(ss \| protein) | its secondary structure shows | 1 for secondary structure, 0 for likely protein | protein classes only |

**The three groups:**
- junk = 1 − P(protein);
- secondary structure = P(protein) × P(ss | protein);
- likely protein = P(protein) × (1 − P(ss | protein)).

The predicted group is the largest of the three.

**Why two outputs rather than one three-way output:**
1. Mixed classes give soft targets instead of being forced to one side.
2. The secondary-structure question is only asked of protein, so junk classes don't distort it.
3. The two cut-offs can be set separately. For sieving, for instance, a class might be discarded only when P(junk) > 0.9, since discarding real particles is the costly mistake.

## Same object

**The question:** are the class averages of a selection projections of one 3D object, and if not, of how many? A dataset can hold several: a contaminant, or the same complex with and without a subunit. A single class average cannot answer this, so this part compares classes.

**Objects in the simulated set:**
- each entry is one object, in all its runs (the map twice, and the low-passed and phase-randomised variants);
- each entry's **composition variant** is another: the map without its smallest chains (`map_variants.py --kinds sub`; [README.md](README.md)). A class of the map and a class of its variant are a pair from the same complex with a part missing.

**The head:** two small parts on the pooled features (256 numbers) that the two outputs above also use:

```text
 pooled features (256) ─ linear ─► embedding e (64 numbers, --embed)

 two classes i, j:   [ |e_i − e_j| , e_i · e_j ]  (128) ─ linear, ReLU (64) ─ linear ─► log-odds that i and j are one object
```

- The pair part sees only the absolute difference and the product, so the answer is the same for (i, j) and (j, i).
- 24,769 more weights at the default width. Embeddings are computed once per class; comparing all pairs of 100 classes is 4,950 evaluations of the small pair part.

**Training pairs:** a pair batch per step, apart from the batch of the two outputs above:
- `--pair-objects` (8) objects, taken as whole entries, so a map and its composition variant come together;
- `--pair-per` (4) protein classes of each, from different runs of the object where it has them. A full-resolution run has three times the weight of a low-passed or phase-randomised one in that draw;
- **only pairs of classes from different runs count.** Classes of one run share its noise level, and every pair of two objects comes from two runs, so with same-run pairs "same noise" would mean "same object". On real data every class has the dataset's noise level;
- **one background radius per pair batch.** Each entry is masked at its own diameter, so the mask's radius would give the object away, while the classes of a real dataset share one mask. Every class of a pair batch gets its own noise added out to one radius, between the widest mask in the batch and the whole box;
- pairs of one object and pairs of two weigh the same in the loss. A log-odds of 0 therefore means the pair is as likely under either, and a prior belief can be added afterwards (`predict --same-prior`).

**Grouping and the number of objects** (`cluster_same`): the classes not called junk are grouped so that the sum of the log-odds within groups is large.
1. Every class starts as its own group. The two groups with the largest mean log-odds between their classes are merged, while that mean is above 0.
2. Class by class, until none moves, a class goes to the group that raises the sum most, or stands alone when its own group lowers the sum and no group raises it.
3. Groups of at least `--min-group` (2) classes are the objects, numbered by falling size. The number of such groups is the estimate. A class in no object is one the selection's other classes do not support.

The number of objects is not a setting: it comes out of the grouping. On made-up log-odds with planted groups, step 2 raised the share of selections with the right number from 62% to 84% when the errors went pair by pair, and changed little when they went class by class.

**What `predict` adds** for a model with this head: the number of objects, each kept class's object (0: in none), and `p_same`, its mean probability of being the same object as the other classes of its object (for a class in none: as those of the nearest object).

## Training

- **Loss:** binary cross-entropy on P(protein), plus binary cross-entropy on P(ss | protein) for protein classes. Each class is weighted so that the three groups weigh the same; the weights come from the training classes' counts. With the same-object head, plus `--pair-weight` (1) times the binary cross-entropy of the pair batch's log-odds ([Same object](#same-object)). `--pair-weight 0` trains the model without the head, exactly as before it existed.
- **Optimiser:** AdamW, learning rate 1e-3, weight decay 0.05, batches of 32.
- **Schedule:** one epoch of linear warm-up, then cosine decay to zero over `--epochs` (40).
- **No choice on validation data:** the number of epochs is fixed, with no early stopping and no epoch picked by validation loss. So the cross-validation numbers are not tuned to the validation classes.
- **Augmentation:** for every class in every epoch:
  - one of the 8 rotations by 90° and mirrors (exact; interpolated rotations would blur the 4–8 Å detail);
  - a circular shift of up to 4 px (8 Å);
  - a swap of the even and odd halves;
  - **fewer particles** (half the classes, `--aug-noise 0.5`): independent noise added to each half as if the class had only a fraction f of its particles, f drawn log-uniformly between 0.05 and 1 (`--aug-noise-min`), so down to a twentieth of the population. The noise has the class's own spectrum and radial profile, from (even − odd)/2, and the average gets the mean of the two additions;
  - **unmasked background** (half the classes, `--aug-bg 0.5`): for a masked class (where its noise falls below a quarter of its level), noise at the class's own level added outside the mask, out to a random radius up to the whole box, as in real class averages that aren't masked tightly.

  After these two, the three channels are scaled again as in the data step. Both need the halves, so they're made on all three channels before `--channels avg` keeps only the average. Checked on the local classes: the fewer-particles noise grows the halves' difference by exactly 1/f, and just outside the mask the background noise rises from 0.23 to 0.74 of the level inside.
- **Evaluation:** logits averaged over the 8 rotations and mirrors.
- **Devices:** CUDA (bfloat16 where supported), Apple MPS, or CPU.

**Real class averages** (`cnn_data.py --labels`, `sscnn.py train --labels`; since 2026-11-27): classes labelled by hand on `label_cavgs.py`'s page join the simulated ones.
- Labels secondary structure, likely protein and junk are used; protein (secondary structure unsure) and unsure are left out.
- A real class's protein fraction is 1 or 0, its entry is `real:<dataset>`, so cross-validation by entry holds out whole datasets. The simulated entries keep the folds they have without real data.
- Real classes take no part in the same-object head, in training or in its tables: their 3D object is not known.
- `cv_report` adds the out-of-fold results of the real classes and of the simulated classes apart, a row per dataset, and the real classes by label in the breakdown.
- No model has been trained on real labels yet.

## Validation

- **Cross-validation by protein:** the entries are split into `--folds` (5) folds at random, with a fixed seed. Each fold's model trains on the other folds' proteins and predicts its own, so every class is predicted by a model that never saw its protein. With 15 entries that's 3 proteins per fold. (`--split run` makes folds of runs instead; only for testing the code on one protein, because it leaks the protein's shape.)
- **Metrics on those predictions:**
  - the confusion matrix;
  - recall and precision per group;
  - balanced accuracy (the mean recall), accuracy, and log loss of the three group probabilities;
  - AUC of P(protein), protein against junk;
  - AUC of P(ss | protein), secondary structure against likely protein, over protein classes.
- **Spread:** the same per fold and per protein. A protein the model fails on shows up here.
- **By kind of class:** the share predicted in each group for:
  - full-map, low-passed and phase-randomised classes, by cutoff and by particle-SNR band (< 0.003, 0.003–0.01, ≥ 0.01). The band uses `snr_px`, the run's noise per pixel expressed as a 150 Å particle's SNR, so runs from before and after the SNR scaling compare;
  - junk classes by their most common junk kind.
- **Noise-level check:** the secondary-structure AUC within each SNR band. If it is well below the overall AUC, the network is reading the noise level rather than the secondary structure. On the local runs (one protein, seven runs) it did exactly that: AUC 0.32 overall, about 0 within each band, because the one noisy full-map run made "noisy" mean "secondary structure". In the full set every run draws its SNR independently, which should break this; giving each entry's variant runs its full-map runs' SNRs would remove it by design.
- **Error galleries:** for each wrong (label, prediction) pair, the most confident errors, captioned with the helix visibility (protein classes) or the junk kind. Full-map classes with low visibility among the errors are probably label noise, not model errors.
- **Fit:** the log gives each fold's balanced accuracy on its own training classes. A low value means the model is underfitting.
- **Curves:** training and validation loss per epoch and fold, in `cv_curves.tsv`.
- **Final model:** trained on every class with the same settings. The cross-validation numbers are its expected performance.
- **Same object**, per fold on its held-out protein classes (by label), so no object was seen in training:
  - **pairs from different runs:** the AUC of the log-odds for pairs of one object against pairs of unrelated proteins, and against pairs of the same complex with a part missing; the share of each called the same (log-odds above 0); the same for pairs with both classes from full-resolution runs;
  - **shortcut checks:** the share of unrelated pairs called the same when the two particles' diameters are within 25%, and when the two runs' noise per pixel is within a factor of 2, each against the rest. Classes of one dataset share a noise level and often a size, so a higher share among similar pairs means too few objects on real data. The size line also shows whether the head does more than compare sizes;
  - **made-up selections:** `--mixtures` (200) per fold, each of 1 to 4 held-out objects with 5–20 classes from each object's full-resolution runs, grouped as `predict` groups them. Half of the selections of two or more objects hold a map and its composition variant. Reported by true number of objects and by kind: the share with the number estimated right, the mean estimate, the mean adjusted Rand index of the grouping, and the table of true against estimated number. The one-object row matters most: most datasets hold one object, and splitting it by view is the expected failure.
- **Real data:** `predict --labels` compares with labels made in `ss_trainer.py` (yes: secondary structure visible; no: not visible, whether protein or junk). It reports the AUC of P(secondary structure) for yes against no, and the groups predicted for each label.

## Running it

```
python3 sscnn.py train   --set SET_DIR --model-dir MODEL_DIR [-- options of cnn_ss.py train]
python3 sscnn.py predict --model-dir MODEL_DIR --stk cavgs_iterNNN.mrc [--cls classdoc_ranked.txt] [--name NAME]
python3 sscnn.py report  --model-dir MODEL_DIR --set SET_DIR
```

`sscnn.py` makes the environment first (numpy and PyTorch in `~/.cache/simple/sscnn_venv`, or `--venv`; the CUDA build when there is a GPU). The same steps without it, with that environment's `python`: `python -I cnn_data.py --set SET_DIR --out MODEL_DIR/data`, then `cnn_ss.py train --data MODEL_DIR/data --out MODEL_DIR`, `cnn_ss.py predict --model MODEL_DIR/model.pt --stk ... --out preds.tsv --html preds.html [--cls ...]` and `cnn_ss.py summary --model-dir MODEL_DIR [--set SET_DIR]`.

**Options of `train`** (after `--` with `sscnn.py train`, or `--train-args` with `all`):

| Option | Default | Meaning |
| --- | --- | --- |
| `--folds` | 5 | 0: the final model only |
| `--no-final` | — | cross-validation only |
| `--keep-folds` | — | keep every fold's model (`cv_fold<k>.pt`) and its held-out same-object log-odds (`cv_same_fold<k>.npz`) |
| `--epochs` | 40 | |
| `--batch`, `--lr`, `--wd` | 32, 1e-3, 0.05 | |
| `--width` | 32 | the stem's channels |
| `--dropout` | 0.3 | |
| `--channels` | `avg+halves` | or `avg` |
| `--aug-noise`, `--aug-noise-min` | 0.5, 0.05 | share of classes given fewer particles' noise; the least particle fraction |
| `--aug-bg` | 0.5 | share of classes given noise outside their mask |
| `--gpu-augment` | off | prepare training batches on CUDA using batched noise and geometric augmentation; requires a CUDA device. Random draws differ from the CPU path, so models are not bit-identical. Collection of the set into `data/` remains on the CPU. |
| `--gpu-cache` | off | with `--gpu-augment`, cache the collected classes and their noise statistics in GPU memory; requires enough GPU memory for the complete data set and training. |
| `--share-eval` | off | reuse cross-validation feature passes for pair embeddings; batch-dependent numerical differences can slightly change pair scores and grouping. |
| `--pair-weight` | 1 | weight of the same-object loss; 0: no same-object head |
| `--embed` | 64 | numbers of the same-object embedding |
| `--pair-objects`, `--pair-per` | 8, 4 | objects of a pair batch; classes of each |
| `--mixtures` | 200 | made-up selections per fold |
| `--min-group` | 2 | classes a group needs to count as an object |
| `--device` | `auto` | `cpu`, `cuda`, `cuda:1`, `mps` |
| `--nthr` | PyTorch's default | CPU threads |

**In `OUT_DIR`:**

| File | Content |
| --- | --- |
| `cv_report.html`, `cv_report.txt` | everything under Validation, with the galleries; the HTML pages (and `predict`'s) have brightness and contrast sliders for the class images |
| `cv_predictions.tsv` | every class: its record, fold, the three probabilities, the predicted group |
| `cv_metrics.json`, `cv_curves.tsv` | the metrics; the loss curves |
| `cv_mixtures.tsv` | every made-up selection: fold, kind, true and estimated number of objects, classes, adjusted Rand index |
| `model.pt` | the final model, its settings and the cross-validation summary (loads with `torch.load(..., weights_only=True)`) |
| `train.log`, `cnn.log` | the logs |
| `data/` | the collected classes: `x.npy` (16-bit), `meta.tsv`, `info.json`. Delete it to collect again |

**Options of `predict`** for a model with the same-object head: `--same-prior` (0.5), the prior probability that two classes not called junk are one object (above 0.5 gives fewer objects), and `--min-group` (the model's, 2).

**Time:** about 5 s per epoch per 140 classes on 16 CPU cores. The 15-entry set has about 3,600 classes, which is about 100 s per epoch on CPU, so 5 folds plus the final model at 40 epochs take about 7 hours. A GPU should take well under an hour. The same-object head adds a pair batch of 32 classes to every step, so a step costs about twice as much.

## Results

Three generations, each cross-validated by protein (every class predicted by a model that never saw its protein), 40 epochs:

| | v1 | v2 | v3 |
| --- | --- | --- | --- |
| proteins / classes | 13 / 2,251 | 32 / 5,310 | 46 / 15,360 |
| variants per entry | one lp, one pr (rotating) | the same | lp and pr at 15, 30 and 50 Å |
| SNR scaled by size, augmentations | no | yes | yes |
| balanced accuracy | 0.871 | 0.876 | 0.911 |
| AUC protein vs junk | 0.995 | 0.976 | 0.995 |
| AUC secondary structure vs likely protein | 0.922 | 0.936 | 0.961 |
| protein classes called junk | 2.8% | 7.9% | 4.7% |
| pr15 classes called secondary structure (high SNR) | — | 58% | 22% |

**v3 in detail** (2026-11-20; MspA and a SARS-CoV-2 RBD–Fab entry were skipped by the map checks):

| Label \ predicted | Junk | Secondary structure | Likely protein | Recall |
| --- | --- | --- | --- | --- |
| junk | 8,727 | 12 | 45 | 0.99 |
| secondary structure | 62 | 1,451 | 230 | 0.83 |
| likely protein | 245 | 209 | 4,379 | 0.91 |

- **Junk:** 99–100% of every junk kind (empty, edge, blob, aggregate, gradient) is recognised.
- **Noise level:** the secondary-structure AUC is 0.89, 0.96 and 0.99 in the particle-SNR bands < 0.003, 0.003–0.01 and ≥ 0.01. It falls only where helices genuinely fade into the noise, so the network doesn't read the noise level.
- **Hard proteins:** the errors cluster by protein. Lowest balanced accuracy:
  - HMG-CoA synthase (EMD-73971), 0.65;
  - serum albumin with four nanobodies (EMD-72279), 0.63: its lobed classes look like aggregate junk;
  - the 20S proteasome (EMD-70078), 0.67;
  - the BAM complex (EMD-71970), 0.67, though its AUCs are 1.00 and 0.98: its classes are ranked right but fall on the wrong side of the cut-off;
  - 14-3-3 (EMD-73503), 0.73.
- **Epochs:** validation loss is lowest near epoch 29 and slightly higher by 40, while each fold fits its own training proteins at 0.96–0.97. More epochs don't help; more proteins do.
- **Real data** (three SIMPLE solve2D runs, no ground truth):
  - **protein against junk:** judged good by eye on a small protein of about 60–80 Å (89 classes) and on a membrane complex (100 classes, most with few particles);
  - **secondary structure:** both classes of a transporter at 8.8 and 10.2 Å are called secondary structure (P ≈ 1.0). No class of the other two is, including their best-resolved ones (7–13 Å by SIMPLE's estimate), which show no rod-like texture by eye.

**v4** (2026-11-26): v3's set with the composition runs added (86 runs, of the 43 entries whose variant could be made; 19,027 classes), trained with the same-object head at `--pair-weight 1`, with v3's epochs, width and channels. Folds and labels of the 15,360 older classes are v3's.

**The three groups, on the 15,360 classes both models predicted:**

| | v3 | v4 |
| --- | --- | --- |
| balanced accuracy | 0.911 | 0.898 |
| log loss | 0.188 | 0.230 |
| AUC protein vs junk | 0.995 | 0.996 |
| AUC secondary structure vs likely protein | 0.961 | 0.952 |
| recall: junk / secondary structure / likely protein | 0.99 / 0.83 / 0.91 | 0.99 / 0.84 / 0.86 |
| likely-protein classes called secondary structure | 209 | 435 |
| pr15 classes called secondary structure (high SNR) | 22% | 34% |

- **v4 is slightly worse**, almost all of it likely-protein classes called secondary structure. Junk is unchanged.
- **The cause is not separated.** v4 differs from v3 in two things at once: the head, and twice as many secondary-structure classes in training (3,543 against 1,743, since the composition variant's classes carry that label). A `--pair-weight 0` model on the same set would tell them apart.
- **v3 stays the exported model** (`weights/cavg_cnn_v3.bin`) for the three groups.
- Over all 19,027 classes: balanced accuracy 0.894, AUCs 0.996 and 0.951. The composition variant's classes are called secondary structure as often as the map's (86–94% at SNR ≥ 0.003).

**Same object, v4** (held-out proteins; pairs of classes from different runs):

| Pairs | Number | Called the same | AUC against pairs of one object |
| --- | --- | --- | --- |
| one object | 449,047 | 86% | |
| unrelated proteins | 6,237,526 | 6% | 0.969 |
| the same complex, a part missing | 268,824 | 41% | 0.798 |

- **Unrelated proteins are told apart well; a missing part is not.** With both classes from full-resolution runs the numbers are the same (AUC 0.976 and 0.794), so resolution is not what limits it.
- **Size is used, noise is not.** Unrelated pairs are called the same in 9% when their diameters are within 25% and in 4% otherwise; in 6% whether or not their noise levels are within a factor of 2.

**Made-up selections** (1,000; held-out objects, 5–20 classes each):

| | Selections | Number right | Mean estimate | Mean adjusted Rand index |
| --- | --- | --- | --- | --- |
| 1 object | 279 | 85% | 1.19 | 0.70 |
| 2 objects | 244 | 67% | 2.20 | 0.71 |
| 3 objects | 237 | 51% | 3.30 | 0.77 |
| 4 objects | 240 | 45% | 4.35 | 0.80 |
| unrelated objects | 364 | 57% | 3.41 | 0.86 |
| a map and its composition variant among them | 357 | 52% | 3.13 | 0.66 |

- **The error is towards too many objects:** the mean estimate is above the truth in every row, and of the 279 one-object selections 43 came out as two or more (35 as two). One object is split, as expected.
- **Too few is rarer:** 21 of 244 two-object selections came out as one.
- **Not looked at:** whether the splits of one object go by view, and the final model on real class averages.

**Common lines instead of the head** (2026-11-26; scratch scripts, not in the repository): two views of one volume share a line in Fourier space, so the best match between the lines of two class averages is a same-object score that needs no trained notion of shape. Tried on the same held-out classes and the same 1,000 selections, with the lines found two ways: plain correlation of sinogram rows, and a small network trained to find the true common line of two classes of one run (its folds are v4's, so it has seen none of a selection's proteins). Scores are turned into log-odds by a logistic fit on other folds' selections and grouped as the head's are. Voting adds, per pair, how well the third classes of the selection agree on the angle between the two views.

| | The head | Learned lines | Learned lines and voting | Plain correlation |
| --- | --- | --- | --- | --- |
| AUC one object vs unrelated (pairs from different runs) | 0.969 | 0.889 | | 0.779 |
| AUC one object vs a part missing | 0.798 | 0.587 | | 0.565 |
| the same two, both classes at full resolution | 0.976 / 0.794 | 0.952 / 0.706 | | 0.818 / 0.580 |
| number right: 1 object | 85% | 85% | 91% | 69% |
| number right: unrelated objects | 57% | 59% | 63% | 30% |
| number right: a part missing among them | 52% | 26% | 25% | 37% |
| number right: all | 63% | 55% | 57% | 43% |

- **Plain common lines do not work** on these class averages, with or without voting.
- **Learned lines match the head on unrelated objects and one object**, and voting helps most where it should: 91% of the one-object selections against 85%.
- **They are much worse at a missing part**, which is the head's weak case too: a complex and the same complex without some chains share most of every common line.
- **Low-passed classes hurt them** (0.889 against 0.952 at full resolution); the head barely notices.
- **The two err on different selections.** Of the 43 one-object selections the head splits, learned lines with voting split 7. A combination was not tried: the head's fold models were not saved.
- **Limits of this test:** the line network was never trained on pairs without a common line, and voting alone, without the pair score, is useless (32% right).

**Do two groups fit one reconstruction?** (2026-11-30; scratch scripts, not in the repository.) A test for a pair of groups rather than a pair of classes, meant as a check on a grouping: are these two groups one object?
- **The fit of a group:** its classes get views from the learned common lines (no symmetry assumed, no refinement: in the pilot, projection-matching refinement made the views worse), a volume is built from them at 5 Å a pixel, and each class is scored by its best correlation with a projection of the volume built without it, to 20 Å.
- **The test:** the mean fit of the classes when both groups are reconstructed as one, minus their mean fit when each group is reconstructed alone. One object: more views of the same thing, the fit holds or rises. Two objects: it falls.
- **Tried on** cnn_v4's made-up selections of one and of two held-out objects. The two groups are the two true objects, or one object's classes split in two: at random, or by true viewing direction (the harder and more realistic split, since one object is split by view).

| Groups | Number | Median change of fit | Called one object (cut at +0.006) |
| --- | --- | --- | --- |
| one object, random halves | 218 | +0.016 | 83% |
| one object, split by view | 99 | +0.013 | 72% |
| two unrelated objects | 137 | −0.041 | 1% |
| a complex and the same with a part missing | 107 | −0.002 | 23% |

- **Unrelated objects are told from one object almost without error** (AUC 0.98 for either split), which is what a wrong split of one object needs to be undone.
- **A missing part is seen better than by pairs of classes** (AUC 0.83 against random halves, 0.78 against a split by view; the head's pairs 0.80, the learned lines' pairs 0.59), but about a quarter of such pairs of groups still pass as one object.
- **The fit of a group alone says nothing** (AUC 0.4 to 0.5): any group of 5 to 20 class averages fits its own volume. Only the comparison works.
- **Limits:** the groups here are the true ones, not those a grouping found; groups hold 3 to 20 classes; the cut was chosen on these selections; 8 s a pair of groups on a GPU. Applied to the head's groups below.

**The head with common lines, and with the reconstruction test** (2026-11-30). The cross-validation was run again keeping each fold's pair scores (`--keep-folds`; `cnn_v4_cv`). Its head counts a little worse than the first run's (60% of the 1,000 selections right against 63%), which is the run-to-run spread. Combinations are logistic fits of the pair scores on other folds' selections; the reconstruction test merges two found groups when they pass, the best pair first, with its cut taken from other folds' true groups.

| Number of objects right | All | 1 object | Unrelated | A part missing |
| --- | --- | --- | --- | --- |
| the head as trained | 60% | 79% | 52% | 52% |
| the head, recalibrated on pairs within selections | 68% | 92% | 74% | 42% |
| the head and learned lines | 62% | 91% | 67% | 34% |
| the head, learned lines and voting | 62% | 91% | 68% | 33% |
| the head as trained, then the reconstruction test | 66% | 92% | 74% | 38% |
| the head recalibrated, then the reconstruction test | 64% | 94% | 78% | 27% |

- **The head's log-odds are set too low for a selection.** A fit of one weight and one offset to the head's own scores gives the largest gain. The head is trained on pairs from different runs with as many same as different; a selection holds same-run pairs and other shares.
- **Common lines add nothing** once the head is recalibrated, as pair scores or as votes.
- **The reconstruction test repairs the same errors as recalibration** (one object split, unrelated objects over-counted) and no more: on the recalibrated head it does harm. Of its 409 merges on the head's groups, 246 joined two true objects, mostly a complex and its part-missing variant.
- **It is weaker on found groups than on true ones:** it passed 57% of the pairs of groups of one object and 8% of the others (72 to 83% and 1 to 23% on true groups). Found groups are smaller and not pure. It costs about 35 s a selection on a GPU.
- **A missing part gets worse with every remedy tried.** All of them merge more; none separates a complex from the same complex without some chains.
- **What to take:** an offset on the head's log-odds (`predict --same-prior` does this; its default 0.5 is too low), not common lines and not the reconstruction test. The offset has not been chosen or tried on real data.

## Limits and next steps

- **Label noise in secondary structure:** full-map classes whose helices don't show are labelled secondary structure. The error galleries show these. A measured label would replace the run's kind with a visibility threshold, set from your own yes/no labels on a few hundred simulated classes spanning the visibility range.
- **Blobs against low-resolution protein:** at 30–50 Å a protein class is a smooth outline, much like an ethane blob or an aggregate. One class average may not settle it. Whether the outline matches the dataset's other classes would. The same-object head compares classes, but only those already called protein: it does not yet feed back into the junk call.
- **The same-object head is untested on real class averages.** What its cross-validation (under [Results](#results)) shows, and what it cannot:
  - **few shapes:** 46 proteins (and their composition variants) are few objects to learn "same object" from. The head does use size (unrelated pairs of similar diameter are called the same twice as often); how much of the AUC of 0.97 against unrelated proteins is size has not been measured;
  - **one object split by view:** 15% of the one-object selections came out as two or more. A prior above 0.5 (`--same-prior`) would trade this against merging; it has not been tuned;
  - **a missing part is seen poorly** (AUC 0.80), so the with-and-without-a-subunit case is the weak one;
  - **the three groups got slightly worse** with this model, cause not separated: train `--pair-weight 0` on the same set before replacing v3;
  - **only two kinds of difference:** unrelated proteins, and a complex without some chains. Conformational states are not in the set, and continuous flexibility has no number of objects;
  - **the composition variant is cut from the map**, not a separate reconstruction: the remaining chains do not relax, and chains are removed smallest first, whether or not that complex exists;
  - **same-run pairs are never trained on**, yet a real dataset is like one run. The cross-validation's selections do hold same-run pairs (each object's two full-resolution runs);
  - **not in SIMPLE yet:** `export_fortran.py` leaves the head out, so `cavg_cnn_predict` gives the three groups only;
  - **no volume is built.** Agreement with an actual reconstruction is a separate check, which SIMPLE has for the stream's 3D stage: `solve3D_cavgs` with `nstates`, then the class averages matched against the state volumes.
- **Simulated junk is five simple kinds.** Real ice crystals, cracks and protein aggregates need real labelled examples.
- **Simulation against real data:**
  - Gaussian noise, no beam-induced motion, no conformational heterogeneity, CTF known exactly;
  - nothing here is trustworthy before it holds on labelled real classes.
- **46 proteins are still few shapes.** The per-protein results in the cross-validation show how much a new shape costs.
- **Fixed sampling:** 2 Å and 320 Å; wider particles are cut off.
- **Halves only from SIMPLE.** Class averages from other software need a `--channels avg` model.
- **Rotation:** the network is not rotation-invariant by construction. It learns invariance from the 8 square symmetries and the data, and evaluation averages over those 8.
