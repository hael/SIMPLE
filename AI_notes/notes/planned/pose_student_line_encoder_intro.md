# Learned features that obey the projection-slice theorem: the radial pose students

Status, 2026-12-16: a scientific introduction to the two experimental architectures of the pose student,
`student_arch=radial` and `student_arch=volume`. It describes the implementation in the working tree
(uncommitted, on `5c9de89d7`). The motivation, the planned comparison and the first workflow check are in
section 7 of [`polar_student_future_directions.md`](polar_student_future_directions.md). Machine-learning terms
are defined where they first appear.

## Summary

The pose student proposes viewing directions for particles that SIMPLE's probabilistic 3D search has not seen.
The search then aligns each particle over the proposed shortlist instead of the whole sphere. The student's
network, HHCNN, scores a particle against 500 templates, one per mirror pair of the direction grid, and learns
each template independently. We describe a variant in which every template is a central section of one learned
three-dimensional volume of features, and the encoder reads each radial line of the particle's polar Fourier
transform on its own. The two choices belong together. A transformation that acts on each radial line separately,
with weights that depend only on the radius, gives the same result whether it is applied to a central section or
to the volume from which the section is cut. The projection-slice theorem, and with it the common-lines relation
between views, therefore holds for the learned features as it holds for the Fourier values. The geometry is fixed;
what the network learns is the transformation applied to every line and the volume of transformed values. Rotations
and reflections on the polar grid act on the encoded lines exactly as on the input. Translations do not pass
through the encoder as built, so tolerance to the residual shift is learned, as today, from shifted copies of the
training particles.

## 1. Background

### 1.1 The pose student and its templates

The pose student ([algorithm page](../../../docs/algorithms/pose_student.md)) is trained on the output of the
probabilistic search. For each training particle the search scores the 1,000 directions of its reference grid
against the teacher's map and returns the physical posterior over them. Folded onto the grid's 500 mirror pairs,
these posteriors are the training targets. For a particle the search has not seen, the student returns a posterior
over the same pairs, and the search aligns the particle over the most probable ones.

In machine-learning terms, the part of a network that turns a particle into numbers is its *encoder*; the numbers
are *features*, organised in *channels*; the network's adjustable numbers are its *weights*; and *training*
adjusts the weights in small steps to reduce a score, the *loss*. Here the loss is the cross-entropy between the
student's posterior and the teacher's.

HHCNN reads the particle's polar Fourier half ring, multiplied by its CTF and scaled per shell by the square root of
the search's shell weight $k/\sigma^2(k)$. Three blocks of 3 by 3 convolutions along the ring and the angle use real
weights, applied alike to the real and imaginary parts. Each block ends with the modulus gate
$g_b(a)=a\,\mathrm{ReLU}(|a|+b)/|a|$ and an average over pairs of rings. A readout reduces the result to eight
channels and a few ring bands and takes the angular harmonic spectrum of the full ring to order 16. Each mirror pair
owns a template in that spectral domain. The score of a class is the best inner product with its template over the
rotation grid and over the reflection.

### 1.2 Common lines

Each template starts as the untrained network's response to a reprojection of the teacher's map. During training,
however, the 500 templates change independently. Nothing in the network expresses the relation that ties the
projections of one molecule together in three dimensions: two projections sample the same Fourier values along the
line where their central sections intersect, their common line. One pair of particles carries little evidence about
its common line at single-particle signal, but a reconstruction pools all pairs. Substituting the least-squares
volume back into the projection-matching objective leaves a sum, over all pairs of particles, of their agreement
along their common lines. The volume evaluates that sum in work proportional to the number of particles, not its
square (section 7.2 of the note). The variant described here gives the student's templates the same structure.

## 2. The fixed geometry

Let the polar transform of particle $i$ be sampled at ring indices $k$ in the band and at angles $\theta$ over half a
turn; the other half is the Friedel mate. Ring $k$ lies at spatial frequency $k/L$, with $L$ the box side in Å. In
SIMPLE's convention the sample $(k,\theta)$ sits at in-plane position $k\,\hat u(\theta)$ with
$\hat u(\theta)=(\sin\theta,-\cos\theta,0)$. For a particle with orientation $R_i$ and residual shift $s_i$, the
projection-slice theorem gives, up to SIMPLE's sign convention for shifts,

$$
x_i(k,\theta)=\sqrt{\bar w_k}\,\Bigl[c_i(k,\theta)\,\hat V\bigl(k\,R_i^{-1}\hat u(\theta)\bigr)\,
e^{-2\pi i\,k\,\hat u(\theta)\cdot s_i/L}+n_i(k,\theta)\Bigr],
$$

where $\hat V$ is the 3D Fourier transform of the density, $c_i$ the CTF, $\bar w_k$ the shell weight and $n_i$ the
noise. The samples at one angle $\theta$, taken over $k$, form a *radial line* of the particle. For a centred
particle they are the values of $\hat V$ along the radial line of 3D Fourier space in the direction
$n=R_i^{-1}\hat u(\theta)$, multiplied by that line's CTF profile. Two particles whose central sections are not
parallel share exactly one such line through the origin.

## 3. The architecture

### 3.1 Radial lines as tokens

Each radial line is one *token*, the unit the network processes. A particle contributes one token per angle of the
calculator's native half ring (220 on bgal). A token holds the line's complex values over the band and the line's
real CTF profile at the same radii. Unlike a vision transformer, whose tokens exchange information through
attention, the encoder never lets one line read another. Section 4 explains why.

### 3.2 The input

The data channel is the particle's observed polar transform, $x_i$ above: not multiplied by the CTF, scaled per
shell by the square root of the mean of the two halves' shell weights, and not normalised per particle. HHCNN's
per-particle band scale would give two clean views different amplitudes along their common line. The CTF channel is
the calculator's CTF at the same radius and angle, so an astigmatic CTF keeps its angular profile.

### 3.3 The line encoder

The encoder $E$ maps one line to features at a coarser set of radii, with the same weights for every line of every
particle. Its input at radius $k$ holds two complex channels: the data value and the CTF value, the latter with zero
imaginary part. Each of three blocks computes

$$
a^{(l+1)}=\mathcal P\Bigl[g_{b^{(l)}}\Bigl(\sum_{j=-1}^{1}W^{(l)}_j\,a^{(l)}(k+j)\Bigr)\Bigr],
\qquad (\mathcal P a)(\kappa)=\tfrac12\bigl[a(2\kappa-1)+a(2\kappa)\bigr].
$$

$W^{(l)}_j$ are real matrices, applied alike to real and imaginary parts: a three-tap convolution along the radius.
$g_b$ is HHCNN's modulus gate, and $\mathcal P$ averages pairs of radii. The first block has `student_width`
channels, and each later block doubles them. After three blocks each output radius $\kappa$ summarises a group of
eight rings. A real pointwise map then forms seven learned output channels. An eighth channel, channel one, passes
the data through: the average of $x_i$ over the same group of eight rings.

Two properties follow from this form. Real weights act alike on the real and imaginary parts, the CTF channel is
real, and the gate depends only on the modulus; hence $E(\bar x, c)=\overline{E(x,c)}$. The Friedel mate of a line
therefore encodes to the conjugate, and the encoded half ring stays Hermitian. And $E$ has no access to the line's
angle or to any other line.

### 3.4 The feature volume and its sections

The feature volume $W$ holds eight complex channels at points of a 3D Fourier lattice, padded twice like SIMPLE's
reconstruction grid. Only the points within reach of the encoder's output radii are stored: one thin shell per
group of eight rings. The volume obeys Friedel symmetry, $W(-q)=\overline{W(q)}$, and is real at the origin. The
template of mirror pair $c$ is the polar section of $W$ in the frame of the pair's representative direction $R_c$
(in-plane angle zero), at the centre radius $\rho_\kappa$ of each group:

$$
t_c(\kappa,\theta)=\frac1{|G|}\sum_{g\in G}\;\sum_{v}K\bigl(v-2\rho_\kappa\,g\,R_c^{-1}\hat u(\theta)\bigr)\,W(v).
$$

$K$ is the separable three-tap Kaiser–Bessel window that `fproject_polar_batch_opt` uses, normalised per axis, and
the average over the point group $G$ makes the sections those of a symmetric volume. The adjoint of this map, a
backprojection with the same weights, carries corrections from the templates back into the volume.

The volume starts where HHCNN's templates start. The untrained encoder is applied to reprojections of the teacher's
map at the representative direction of every mirror pair, computed with a unit CTF; the encoded lines are
backprojected and divided by the summed interpolation weights at each point. Every template then reads the same
three-dimensional values, so two templates whose sections cross share the values along their common line.

### 3.5 Readout and training

Particle and template pass through HHCNN's readout: an average over ring bands and the angular harmonic spectrum of
the full ring to order 16, $F(m)$ for the particle and $T_c(m)$ for the template. The score of class $c$ at rotation
$r$ of an $N$-step grid is

$$
S_c(r)=\frac1N\Bigl[\operatorname{Re}P_c(0)+2\sum_{m=1}^{16}\operatorname{Re}\bigl(P_c(m)\,e^{2\pi imr/N}\bigr)\Bigr],
\qquad P_c(m)=\sum_{\text{channels, bands}}F(m)\,\overline{T_c(m)},
$$

and it is also evaluated with $F(m)$ replaced by its conjugate, the reflection. The class logits are formed from
these scores as in HHCNN, and the posterior is their softmax. Training minimises the cross-entropy against the
teacher's folded posterior, with HHCNN's step rule (Adam, which scales each step by running averages of past
gradients), mini-batches, shift perturbations and early stopping on held-out micrographs. The gradient reaches the
encoder's weights directly, and reaches the volume's coefficients through the adjoint of the readout and of the
section map; Adam updates each coefficient.

### 3.6 The control without sharing

`student_arch=radial` is the same network with independent templates. They start as the readout of the initial
volume's sections, identical to the shared student's at the same seed and width, after which the volume is
discarded and each template is trained on its own. The difference between the two radial students measures the
effect of sharing; the comparison with HHCNN measures the effect of the whole change.

## 4. Consistency with the projection-slice theorem

**Proposition.** Let $E$ act on each radial line separately, with weights that depend only on the radius, and let
$E_3$ apply $E$ to every radial line of a 3D Fourier volume: $(E_3U)(k\,n)=E\bigl(U(\cdot\,n)\bigr)(k)$ for every
unit direction $n$. Then for every orientation $R$ and angle $\theta$,

$$
E\bigl(S_RU\bigr)(k,\theta)=(E_3U)\bigl(k\,R^{-1}\hat u(\theta)\bigr),
$$

where $S_R$ cuts the central section at orientation $R$. Encoding a section equals cutting the section from the
encoded volume. *Proof.* The line of $S_RU$ at angle $\theta$ is the line of $U$ in the direction
$n=R^{-1}\hat u(\theta)$, and $E$ reads nothing else. $\square$

**Consequence.** For a clean, centred particle with unit CTF, the data channel is a section of $\sqrt{\bar w}\hat V$
(the shell weight is a function of radius only) and the CTF channel is the constant one on every line. The encoded
lines are then sections of one volume, $E_3(\sqrt{\bar w}\hat V)$. Two such particles give identical encoded values
along their common line, and a template cut from that volume agrees with every such particle at its orientation:
the common-lines relation of the Fourier values holds in feature space.

**Why not more.** An encoder that also reads neighbouring angles, as HHCNN's 3 by 3 kernels do, loses this property.
The neighbours of the line at $\theta$ lie in the directions $R^{-1}\hat u(\theta\pm\Delta\theta)$, which depend on
the particle's whole orientation, not only on the line's direction. Two particles sharing a line have different
neighbours, so their encoded common line differs, and no single volume reproduces both. Operations across lines are
still allowed after encoding, provided they act identically on the particle and the template: the readout's angular
spectrum and rotation search compare two encoded half rings and do not need the proposition.

**Symmetries.** A rotation of the particle by one grid step permutes its lines cyclically, conjugating the line that
wraps past the end of the half ring; a reflection reverses their order with a conjugation. Because $E$ acts on each
line alone and commutes with conjugation, it permutes the encoded lines in the same way. Rotation and reflection
*equivariance* on the grid (transforming the input transforms the output the same way) therefore come with the
design, without the angle-symmetric kernels HHCNN needs for the reflection.

**On real particles** the CTFs of two views differ, so their encoded common lines agree only to the extent that the
encoder has learned to remove the CTF, and with noise only on average. On the grid the proposition also holds only up
to interpolation, since a particle's lines are sampled at grid angles and the volume is read by Kaiser–Bessel
interpolation. The note's first check measures both on simulated projections.

## 5. Translations and training with shift perturbations

A residual shift $s$ multiplies the line at angle $\theta$ by a phase ramp along the radius,
$e^{-i\alpha(\theta)k}$ with $\alpha(\theta)=2\pi\,\hat u(\theta)\cdot s/L$. The slope is the component of the
shift along the line's direction: largest for lines parallel to $s$, zero for lines perpendicular to it. The CTF is
real and centred, so the CTF channel does not change.

Each operation of the encoder treats such a ramp differently:

- The gate depends only on the modulus, so $g_b(e^{i\phi}a)=e^{i\phi}g_b(a)$: it passes a ramp through exactly.
- A radial convolution gives
  $\sum_j W_j\,a(k+j)\,e^{-i\alpha(k+j)}=e^{-i\alpha k}\sum_j\bigl(W_je^{-i\alpha j}\bigr)a(k+j)$: the same ramp on
  the output, with each tap's weight turned by a phase. That is close to the unshifted result only while the ramp
  turns little across the encoder's reach along the radius.
- The CTF channel is mixed into the data channel by addition in the first block. A shift turns the data channel and
  leaves the CTF channel fixed, so the first block's output is not a turned copy of the unshifted one.

The encoder as built therefore does not carry a shift through. Its reach is also long: with pooling between the three
three-tap blocks, each output radius depends on 22 consecutive rings, the whole 15 Å band on bgal ($L$ = 326 Å).
Across that reach a 2 Å shift along the line turns the ramp by 0.85 rad, and a 6 Å shift by 2.5 rad.

Tolerance to the residual shift is therefore learned. As for HHCNN, every training row is perturbed in every epoch
by a shift drawn from a disk of three times the centring width (6 Å in `validate_pose_student`), applied through
the calculator's phase ramps before the line enters the encoder. The templates stay centred, and the network is not
asked to estimate the shift: the alignment after prediction searches shifts over a disk of three widths of a 10 Å
prior. All students compared see the same perturbations, and the existing shift check (how much the posterior
changes for a 2 px shift; near 0.7 in total variation for HHCNN) measures each one's tolerance.

## 6. What is learned and what is fixed

| Fixed by the physics or the design | Learned |
|---|---|
| The geometry of central sections; the direction grid and its mirror pairs | The encoder's radial kernels and gate biases, shared by every line of every particle |
| The shell weights and the CTF profile in the input | The feature volume, shared by every template (volume student) or 500 independent templates (radial control) |
| The readout's band average, angular spectrum, rotation search and reflection | The readout's channel map and the logit scale |
| The teacher's posteriors, which are the targets | |

Two limits frame what the learned parts can add. If only channel one carried signal, the volume would hold the map's
band averages, the templates would be its sections, and the student would compare averaged particle lines with
averaged map lines. That is a matched filter much coarser than the search the student is trained on. The learned
channels must add what such a filter lacks. Operations along a line offer three kinds of gain:

- weighting radii beyond the fixed shell weights, of which the whitening weight is the simplest example;
- smoothing along the radius, legitimate because the transform of a particle of diameter $D$ varies little over
  $1/D$ in frequency, so neighbouring rings of a line carry partly the same signal;
- handling the CTF's zeros and envelope from the line's own profile.

The volume relates to a reconstruction as the features relate to the Fourier values. In the supervised student it is
learned, starting from a reconstruction. Given orientations, or posterior-weighted orientations, it could instead
be reconstructed from encoded particles with the reconstruction's own accumulation and solve, as the note proposes
for de novo determination.

## 7. Open design points

Three properties of the implementation deserve a decision before the comparison across seeds:

1. **Channel one is not the classical comparison.** It averages the observed line, which carries the CTF once, and
   is compared with a CTF-free section. Its contribution to the score therefore weights each shell by the CTF itself,
   not by its square as the search's cross term $\operatorname{Re}\langle c\,x,\,t\rangle$ does, and contributions
   of opposite CTF sign cancel inside an eight-ring group that spans a CTF zero. Passing the CTF-multiplied line
   through, which is HHCNN's input, would put the search's comparison inside the model. Section 7.4 of the note
   intended this and states it inexactly.
2. **The CTF enters by addition.** A real CTF channel mixed additively keeps the conjugation symmetry and the
   proposition for unit CTF. A real gain per radius, computed from the CTF profile and multiplying the data channel,
   would keep the phases as well. Combined with a shorter reach along the radius, that would make the encoder carry a
   small shift approximately as a phase ramp (section 5).
3. **The radial resolution is eight rings.** Pooling divides the number of radii by two in each block, with integer
   division. On bgal's 22 rings the encoder outputs two radii, the centres of rings 1 to 8 and 9 to 16, and the
   volume holds two shells. The outer rings reach the output only through the convolutions' edge taps, and channel
   one does not average them at all. HHCNN shares this pooling. Orientation information grows with frequency, so the
   outermost rings are the ones the search weighs most.

## 8. Relation to other architectures

- **HHCNN.** The radial students keep its Hermitian channels, real weights, modulus gate, ring pooling and harmonic
  readout with rotation search. They drop its angular kernels, and the volume student replaces its free templates by
  sections.
- **Harmonic networks** (Worrall et al., 2017) and equivariant pose encoders in real space (de Ruijter and Cesa,
  2024) build rotation equivariance into image filters. Here it is exact on the polar grid because a rotation only
  permutes the tokens.
- **Vision transformers on polar Fourier grids** (NUViT; Gu, Heeter and Zhong, 2026) cut the polar grid into patches
  that attend to one another, with an absolute position encoding of radius and angle, and build in neither the CTF,
  nor whitening, nor rotation equivariance, nor the projection-slice relation. Here the tokens do not attend to one
  another; their relation is carried by the volume.
- **Polar transformers for joint denoising** (arXiv 2506.11283, 2025) use rotation-preserving attention between
  images on polar grids, relating particles in 2D rather than through a 3D volume.
- **Amortised encoders with learned decoders** (cryoDRGN, Zhong et al., 2021; cryoAI, Levy et al., 2022) predict a
  latent variable or a pose and render it with a neural decoder. Here the decoder is the projection-slice theorem
  applied to a feature volume, with nothing to learn in it.
- **Reference-conditioned estimators** (ARCHER; Nguyen and Pham, 2026) encode CTF-free reprojections with a second
  network and compare embeddings; on real data the classical matched filter was ahead of it. Here particle and
  templates share one encoder through the volume.
- **Common-lines methods** (Singer and Shkolnisky, 2011) detect each pair's common line and synchronise the pairs.
  Here no pairwise relation is ever formed; the volume pools them.

## 9. Limitations

- The encoder sees no pattern spanning several angles of one image. Such patterns are not 3D quantities, but they
  may help to classify, and the cost is measured by the comparison with HHCNN.
- Consistency between views is exact only for clean, centred data with equal CTFs (section 4).
- The shift is neither removed nor carried through the encoder (section 5); it remains a searched variable.
- The volume describes one consensus structure. Flexibility, junk and errors particular to one data set are left to
  the teacher's posteriors and the search.

## References

- Gu, J., Heeter, R. C., Zhong, E. D. NUViT: Vision transformers for Fourier-space data. arXiv:2610.32041 (2026).
- Joint denoising of cryo-EM projection images using polar transformers. arXiv:2506.11283 (2025).
- Levy, A. et al. CryoAI: amortized inference of poses for ab initio reconstruction of 3D molecular volumes from
  real cryo-EM images. ECCV (2022), 540–557.
- Nguyen, N. D., Pham, B. ARCHER: Amortized cross-specimen pose estimation for cryo-electron microscopy.
  arXiv:2608.22029 (2026).
- de Ruijter, J., Cesa, G. A D4-equivariant pose encoder for cryo-EM. ICLR 2024 GEM workshop (as cited in
  `completed/learned_pose_state_assignment.md`; title not checked).
- Singer, A., Shkolnisky, Y. Three-dimensional structure determination from common lines in cryo-EM by
  eigenvectors and semidefinite programming. SIAM J. Imaging Sci. 4, 543–572 (2011).
- Worrall, D. E. et al. Harmonic networks: deep translation and rotation equivariance. CVPR (2017).
- Zhong, E. D., Bepler, T., Berger, B., Davis, J. H. CryoDRGN: reconstruction of heterogeneous cryo-EM structures
  using neural networks. Nat. Methods 18, 176–185 (2021).
