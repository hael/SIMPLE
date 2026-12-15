# Comparing ARCHER and HHCNN in SIMPLE

**Proposed experiments · 14 December 2026.** Can the released ARCHER model narrow SIMPLE’s pose search on a new molecule? Does training on the ambiguity of each observed particle let us search fewer directions at the same map quality?

## 1. Establish the ARCHER baseline

Run the published `archer_base_2M.pt` checkpoint on CUDA. Export RELION STAR metadata and particle stacks from SIMPLE, supply a coarse MRC reference, and import the predicted angles to reconstruct in SIMPLE. Start with the upstream geometry self-test and a shifted asymmetric phantom of known pose. Verify particle IDs, half-set assignments, rotation convention, shift sign, CTF sign and pixel size through the round trip. Use EMPIAR-10409, an upstream worked example, for the first real-data check. Record the code revisions, checkpoint checksum and hardware. [ARCHER release](https://github.com/ndnng/ARCHER#inference----posing-your-own-particles) · [SIMPLE STAR exchange](../../../docs/guides/project_workflows.md#exchanging-particles-with-relion-star-files)

## 2. Compare candidate lists through one aligner

Use ARCHER’s first forward pass. Its inference script computes a probability for every 3D rotation before returning the best pose. Add an experimental exporter that bins those probabilities onto SIMPLE’s viewing-direction grid, sums over in-plane rotations and symmetry equivalents, then folds mirror pairs exactly as the pose student does. Check that the sum stays one and a planted direction lands in the expected pair. SIMPLE aligns both members of each shortlisted pair. [ARCHER scoring code](https://github.com/ndnng/ARCHER/blob/main/scripts/infer.py) · [SIMPLE pose student](../../../docs/algorithms/pose_student.md)

Use beta-galactosidase, streptavidin and TRPV1 as development sets. On identical particles, compare frozen ARCHER, the existing specimen-trained HHCNN and a coarse classical correlation ranking. Give each the same reference, starting shifts, frequency band and SIMPLE aligner. Sweep shortlist sizes of 1, 4, 16 and 64 pairs. Aligning all directions supplies the map and timing baseline. Fit the specimen-trained control on a separate particle subset. Report upstream ARCHER’s own refinement as a separate end-to-end comparator.

## 3. Isolate the value of the training target

Train two otherwise identical HHCNNs that encode each supplied reference’s projections. Match training molecules, particles, physical frequency sampling, grid, model size, seeds and compute. One learns ARCHER-style soft labels centered on the deposited pose. The other learns SIMPLE’s probabilities for competing directions. Generate these once per training particle by scoring the fixed refinement map with its shifts, CTF and estimated noise spectrum. Save the rows and record their generation cost. Existing refinements supply the maps and metadata. [ARCHER training objective](https://arxiv.org/html/2608.22029#S3.SS3) · [SIMPLE teacher rows](../../../docs/algorithms/pose_student.md#training)

Freeze both models. Hold out whole molecular families and acquisition sessions. Give each test target a low-pass reference built independently of the scored particles. Check families against ARCHER’s published training inventory where possible and flag uncertain overlap. Select each method’s shortlist rule and one common map-quality tolerance on development data before opening the test results.

## What would justify the extra work

For each target, report the number of ranked pairs needed to capture 95% of SIMPLE’s full-search probability mass. This is a retrospective diagnostic. Use each frozen shortlist rule for the timed reconstruction. Compare independent half-map FSC at 0.143 and wall time including reference encoding, prediction, candidate conversion and physical alignment. Report differences per molecule and include the fraction of particles that exhaust the shortlist budget.

Use released ARCHER if it matches full-search map quality within the agreed tolerance and is the fastest qualifying method. Pursue physical-posterior training if it repeatedly beats the pose-label control on time at matched map quality across held-out families and improves on the practical baselines. If neither learned method saves time against classical search, keep the classical route.
