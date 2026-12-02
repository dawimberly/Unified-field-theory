# Plain-English study guide to the release-time paper

Date: 1 December 2026 (America/Chicago).

Paper: Dan Wimberly, *Causality and absolute photoionization bounds on a
universal photoemission release time*, working paper v5.8 (1 December
2026; not peer reviewed). Source: `docs/paper/release_time_bounds.tex`,
commit `d0e1639a53ebc849a135d83610f54cd154d690b6`.

This guide is for explaining the paper to a physicist in your own words.
It is written at a precalculus level. Every number is taken from the
paper. Nothing is invented, and nothing is rounded past what the paper
already quotes.

How to use it: read Part 1 until you can tell the story without looking.
Then practice the ten answers out loud. The glossary is for words you
can use, not words you have to use.

---

## 1. The whole argument, in plain words

**The question.** When a photon knocks an electron out of an atom
(photoemission), is the electron released at once, or after a short
wait? The paper tests a bold version of that idea: a *universal release
time* \(\tau_c\) (say "tau-c"), the same waiting time for every atom,
every electron shell, and every energy — as if every door in a building
had the same brief pause before it opened.

**How short is short?** An attosecond (as) is \(10^{-18}\) seconds. A
zeptosecond (zs) is a thousand times shorter, \(10^{-21}\) seconds, so
\(1\,\mathrm{as} = 1000\,\mathrm{zs}\). Light crosses a hydrogen atom
(the Bohr radius) in \(177\,\mathrm{zs}\). In one attosecond, light
travels only a few atomic diameters. The times in this paper are
therefore times for light to cross part of an atom.

The idea was motivated by a hydrogen-molecule (\(\mathrm{H}_2\))
experiment (Grundmann and co-authors). A reanalysis finds only a weak
leftover slope: \(+171\pm 130\,\mathrm{zs}\) against a simple geometric
model (not statistically significant, \(1.3\) standard deviations), and
\(+106\pm 124\,\mathrm{zs}\) against a detailed quantum calculation
(consistent with zero at \(0.9\) standard deviations). That leftover is
an *angle-dependent* term, bounded by \(|d|<350\,\mathrm{zs}\) at
\(95\%\) confidence. Combined with a \(0.9\,\mathrm{as}\) ceiling from
one reading of the same data, this suggested a *motivating range* of
about \(0.35\)--\(0.9\,\mathrm{as}\) (\(350\)--\(900\,\mathrm{zs}\)).
That is a motivation, not a discovery. Nothing in the data puts a floor
under a delay that is the same in every direction, and no published data
set in these tests shows an anomaly that can be blamed on a universal
release delay. The only real time-domain ceiling is an attoclock
reanalysis, \(\tau_c\lesssim 10.3\,\mathrm{as}\), and even that assumes
the delay shows up directly in the laser-referenced offset.

**The key idea: a filter that only dims a signal cannot also be a pure
delay.** If the release is *causal* — the electron cannot leave
*before* the photon arrives — and the waiting-time pattern is a simple
positive fade-out, like air leaving a punctured tire, then a standard
theorem of causal response, the Hilbert or Kramers–Kronig relation,
locks lag to dimming. A tone knob that only turns the treble down, and
that cannot make sound before you play a note, must also add a little
lag. You do not get the lag and keep the volume unchanged. This is the
*minimum-phase* reading. Writing \(x = E\tau_c/\hbar\), the surviving
fraction of the absorption is \(1/(1+x^2)\) and the missing fraction is
\(x^2/(1+x^2)\). That is ordinary algebra: once \(x\) is of order
\(1\), much of the signal is gone.

Two other readings do not dim the signal. A *clock offset* (pure delay)
is like setting every clock in the building five minutes slow:
everything is late by the same amount, visible only against an outside
clock. An *all-pass* is a causal, energy-dependent delay — largest at
low energy, falling toward zero at high energy — with no volume change.
It is not a simple positive wait. It is more like a click now plus a
negative echo after: mathematically allowed and causal, but it needs a
mechanism, which the paper does not have.

**What the X-ray data rule out.** At keV X-ray energies the
minimum-phase formula is brutal: the motivating range would suppress
photoabsorption by \(74\)--\(99\%\). Silicon X-ray attenuation, compared
with first-principles (*ab initio*) calculations rather than a table
that might already have been fitted to the same data, agrees at the
\(5\)--\(10\%\) level, not at \(74\)--\(99\%\). That excludes any
minimum-phase \(\tau_c\) above about \(48\,\mathrm{zs}\) at a \(5\%\)
tolerance, or \(69\,\mathrm{zs}\) at \(10\%\). These zeptosecond
bounds hold only within this kernel class (minimum-phase,
\(|H|\le 1\)). They are *assumed tolerances*, not confidence limits.

If the missing X-rays were still absorbed but diverted into a
non-ionizing channel, attenuation could look normal while the ion yield
per absorbed photon dropped. A gas detector compared with a cryogenic
radiometer (which measures heat, hence total photon energy) agrees at
the few-percent level, excluding a diverted delay above about
\(113\,\mathrm{zs}\) at an assumed \(4\%\) tolerance
(\(139\)--\(163\,\mathrm{zs}\) at \(6\)--\(8\%\)). The
\(0.35\,\mathrm{as}\) edge would produce a \(28.7\%\) deficit at that
energy, so it is excluded for any tolerance below \(29\%\). The worst
mix of deletion and diversion is excluded above \(125\,\mathrm{zs}\).
Headline, within that same kernel class: \(48\)--\(69\,\mathrm{zs}\)
if the flux is deleted, \(113\,\mathrm{zs}\) if it is diverted, and
\(125\,\mathrm{zs}\) for any mix of the two. All sit well below
\(350\,\mathrm{zs}\).

**The sum rule: the total is conserved.** An atom's total absorption
budget, added up over all energies, is fixed (the Thomas–Reiche–Kuhn
sum rule). A minimum-phase kernel can only *remove* strength, never add
it back, so any payback must come from a mechanism outside the kernel.
That is a second strike against this reading, not just a loophole. At
the bounds the missing budget is \(0.075\) electrons per silicon atom at
\(48\,\mathrm{zs}\), and \(0.40\) for argon at \(113\,\mathrm{zs}\); the
paper assumes any payback lies outside the tested windows, for example
below \(200\,\mathrm{eV}\), where the tables are already uncertain. In
the \(0.35\)--\(0.9\,\mathrm{as}\) range the hole is large
(\(0.74\)--\(1.65\) electrons per silicon atom; the whole \(K\) shell
carries \(1.48\)), and a check against silicon's measured refractive
index independently rules that range out. If the strength were not paid
back, argon's optical refractivity would change elevenfold at the gas
bound.

**Why the simplest model fails, including renormalization.** Could a
real "side room" at the nucleus — an extra mode the electron briefly
couples to — produce such a delay? The cleanest version is a *contact*
coupling: the electron feels the extra mode only at the nucleus. In
three dimensions a point-like force gives infinite answers, the way a
formula can blow up when you divide by zero. *Renormalization* is the
honest fix: pretend the point has a tiny size, subtract the infinity,
and see what finite leftover remains. One dial, \(\lambda\), is left;
the hook's strength is already fixed by the free-electron width, so
\(\lambda\) is the only free parameter.

That dial cannot save the model. The shift it produces in hydrogen's
ground state is tied to the leftover delay by a simple inverse relation:
a smaller shift means a smaller delay. The shift also looks just like a
change in the proton's size, so ordinary hydrogen cannot tell the two
apart. A muon orbiting a proton (muonic hydrogen) would not feel an
electron-only mode, so comparing the two proton-size measurements is the
test, and the conclusion does not depend on how the proton-radius puzzle
is resolved. At an assumed \(10\,\mathrm{kHz}\) tolerance, \(\lambda\)
would have to be at least about \(6.5\times 10^{11}\) — a wildly
unnatural fine-tuning — and less than one part in ten billion of the
desired delay would survive. Even a loose \(1\,\mathrm{meV}\) tolerance
leaves under \(0.1\%\). The setting of \(\lambda\) that best reproduces
the delay moves the spectrum by electron volts. Within the model's
assumptions (one mode, coupled at the nucleus, non-relativistic
electrons), every value of the free parameter is ruled out.

**What is left.** The minimum-phase "simple wait" is excluded. What
remains is a global clock offset, allowed anywhere under the
\(10.3\,\mathrm{as}\) attoclock ceiling, or a phenomenological all-pass
shape, which would need a mechanism and a much harder experiment to
test. Neither is a claim that a universal release time has been seen.

### Numbers worth memorizing

- Motivating range: \(0.35\)--\(0.9\,\mathrm{as}\) (\(350\)--\(900\,\mathrm{zs}\)). Motivation only; not a lower bound on a universal delay.
- Time-domain ceiling: \(\tau_c\lesssim 10.3\,\mathrm{as}\) (attoclock, \(95\%\) sensitivity, under an assumed transfer).
- These zeptosecond bounds hold only within the minimum-phase, \(|H|\le 1\) kernel class.
- If the flux is deleted (silicon attenuation vs first-principles theory): \(\tau_c < 48\,\mathrm{zs}\) at \(5\%\), \(< 69\,\mathrm{zs}\) at \(10\%\).
- If the flux is diverted (gas monitor vs radiometer): \(\tau_c < 113\,\mathrm{zs}\) at \(4\%\) (\(139\)--\(163\,\mathrm{zs}\) at \(6\)--\(8\%\)).
- Worst mixture of the two: \(\tau_c < 125\,\mathrm{zs}\).
- The \(0.35\,\mathrm{as}\) edge is excluded for any tolerance below \(29\%\) on the argon \(K\)-line gas test (a \(28.7\%\) predicted deficit).
- At that motivating range, keV photoabsorption would be suppressed by \(74\)--\(99\%\).
- Contact-model fine-tuning: \(|\lambda|\gtrsim 6.5\times 10^{11}\) at \(10\,\mathrm{kHz}\), with under one part in \(10^{10}\) of the delay left.
- Ossiander helium comparison: a constant offset is not constrained.
  The all-pass is excluded at \(95\%\) only for
  \(8.9\,\mathrm{as}<\tau_c<1.2\,\mathrm{fs}\) (theory uncertainty
  neglected), which does not reach the motivating range (where the
  predicted signal is \(0.1\)--\(2.3\,\mathrm{zs}\)).

## 2. Ten questions a professor is likely to ask

Each answer is meant to be said out loud, in about a minute. The first
sentence is the headline; the rest is the backup.

### 1. What's the motivation?

The motivation is a reanalysis of the Grundmann \(\mathrm{H}_2\)
zeptosecond birth-delay experiment, not a new measurement of my own, and
not a statistically significant anomaly. Against a simple geometric
model there is a leftover angle slope of \(+171\pm 130\,\mathrm{zs}\),
which is only \(1.3\) standard deviations. Against a published
correlated Schrödinger-equation comparison it is
\(+106\pm 124\,\mathrm{zs}\), consistent with zero at \(0.9\) standard
deviations, and that implies \(|d|<350\,\mathrm{zs}\) at \(95\%\)
confidence for an extra *angle-dependent* term. Combined with a
\(0.9\,\mathrm{as}\) ceiling from one reading of the same data, that
suggested a motivating range of about \(0.35\)--\(0.9\,\mathrm{as}\).

I want to be clear what that is not. It is not a window for a
universal, direction-independent delay. The \(0.35\,\mathrm{as}\) edge
bounds an angle term, which cancels for an isotropic delay, and nothing
in the data bounds \(\tau_c\) from below. No published data set in these
tests shows an anomaly that can be attributed to a universal release
delay. The paper is a test of the hypothesis, not a claim that the delay
exists. The motivation is the weakest part of the paper; the bounds are
the part I would stand on.

### 2. Isn't this already ruled out by Ossiander?

No. A constant universal delay is invisible to that experiment, because
the "absolute zero" is set by a calculation that has no such term.

Ossiander 2017 measured the delay between direct and shake-up
photoemission in helium at photon energies of \(93.9\)--\(113.0\,\mathrm{eV}\),
found agreement with a two-electron Schrödinger calculation within the
sub-attosecond standard error, and then used that calculation to turn
the relative measurement into an absolute timing. The quoted "absolute
zero of time" is therefore a theory-anchored zero. It assumes the
calculation is complete — it has no release term — and that agreement
on a difference validates the absolute value. A constant offset cancels
in the difference and is not constrained. The paper now says this
explicitly.

An energy-dependent all-pass does not cancel completely, because the
shake-up electron is slower by \(40.8\,\mathrm{eV}\). The published
experiment-minus-theory differences are \(+0.1\), \(+0.4\), \(+0.9\)
and \(+0.9\,\mathrm{as}\), with standard errors \(0.85\)--\(1.60\,\mathrm{as}\)
(weighted mean \(0.50\pm 0.52\,\mathrm{as}\)). Neglecting the theory
uncertainty, which is not quoted, that excludes the all-pass at
\(95\%\) only in a window \(8.9\,\mathrm{as}<\tau_c<1.2\,\mathrm{fs}\),
not the motivating range, where the predicted signal is only
\(0.1\)--\(2.3\,\mathrm{zs}\). Ossiander 2018's "atomic chronoscope"
was read at abstract level only; if it is anchored the same way,
"instantaneous" still means no delay beyond a theory-referenced zero.

### 3. What did you assume?

The important assumptions are labelled in the paper, and nothing was
tuned to improve agreement.

First, the energy variable in the kernel is taken to be the
photoelectron's kinetic energy. If you use the photon energy instead,
which is larger, the minimum-phase exclusion only gets stronger. A much
*smaller* variable would weaken the bounds, and I can say by how much if
you want.

Second, the main exclusion is for a coherent, causal, minimum-phase
kernel — the "simple positive wait." Short-timescale positive kernels
are similarly constrained. An all-pass or a pure clock offset is a
different reading, and is not excluded by the same X-ray argument.

Third, the numerical bounds use *assumed tolerances*, not confidence
limits: \(5\)--\(10\%\) for silicon attenuation, taken from the cited
theory-experiment spread and fixed before the comparison; \(4\%\) for
the gas monitor, with \(6\)--\(8\%\) also reported; and \(1\%\) for a
conditional photodiode bound that I would not lead with.

Fourth, if missing oscillator strength is compensated, that
compensation is assumed to lie outside the tested windows, for example
below \(200\,\mathrm{eV}\). The kernel itself cannot do the compensating.

Fifth, the attoclock ceiling assumes the delay transfers directly to the
laser-referenced offset. The contact-model exclusion assumes one mode,
coupled at the nucleus, with non-relativistic electrons, and that the
mode is electron-specific, so muonic hydrogen does not see it. Solids
are used as targets only under the universality assumption: the same
\(\tau_c\) for every atom and shell.

### 4. What would change your mind?

Several things, and I want to distinguish weakening a bound from
actually finding a delay.

The minimum-phase exclusion depends on the energy variable. The bounds
scale as \(1/E\). At a \(5\%\) tolerance they become \(15\,\mathrm{as}\)
at \(10\,\mathrm{eV}\) and \(1.5\,\mathrm{as}\) at \(100\,\mathrm{eV}\),
and the motivating range is excluded only for a variable of
\(0.43\,\mathrm{keV}\) or more at \(0.35\,\mathrm{as}\), or
\(0.17\,\mathrm{keV}\) at \(0.9\,\mathrm{as}\). If someone can show that
the right variable is a small energy difference, the X-ray argument no
longer kills that range.

The tolerances are assumed. The \(0.35\,\mathrm{as}\) edge is excluded
for any tolerance below \(29\%\) on the argon \(K\) line. Above that,
that particular comparison still bounds \(\tau_c\), only more weakly
(\(551\,\mathrm{zs}\) even at \(50\%\)), and the silicon attenuation and
refractive-index arguments would still have to be answered.

A new microscopic model that is not the ones we tested — for example a
coupling not at the nucleus, or several modes, or a relativistic
treatment — could revive a mechanism, if it also survived hydrogen
spectroscopy.

What would actually *support* the hypothesis is new absolute data
showing a \(74\)--\(99\%\) suppression or ionization deficit of the
predicted shape. For what is still allowed, a much better attoclock
(total uncertainty \(0.213\,\mathrm{as}\) or better) could exclude
\(\tau_c\ge 0.35\,\mathrm{as}\) at \(95\%\), and a two-line keV scan
through the half-magnitude energy, after a calibrated subtraction of the
ordinary atomic delay, could test the all-pass shape.

### 5. Can you explain minimum-phase, all-pass, and a clock offset in one minute?

Yes, they are three different readings of the same idea, "a universal
release time."

Minimum-phase is the natural "simple wait": a positive waiting-time
pattern, causal, with the least lag possible for a given dimming. For
that class, causality locks dimming to delay. At keV energies that
dimming would be huge, and that is what the X-ray data rule out.

A clock offset is a pure time translation, the same lag at every energy,
with no dimming. It is like every clock in the lab being set late by
\(\tau_c\). Relative measurements miss it. You need an absolute clock,
referenced to the driving field, and you need a reason why the lag
relative to that field would be nonzero. None is offered. It is allowed
anywhere under the \(10.3\,\mathrm{as}\) attoclock ceiling.

An all-pass keeps the volume unchanged but still has an energy-dependent
delay, largest at low energy and falling at high energy. It is causal,
but it is not a positive waiting-time density, and it requires a
universal amplitude zero — the same extra parameter in every atom and
shell — for which we have no mechanism. The microscopic realizations we
tested fail or need strong tuning. We treat it as a phenomenological
shape, not as a derived model.

### 6. Why should I trust the \(48\)--\(69\,\mathrm{zs}\) bound when theory and experiment already disagree at \(5\%\)?

Because that disagreement is already built into the bound, and it is why
I report two numbers rather than one. Tran, Chantler and Barnea, using
the X-ray extended-range technique on silicon at \(5\)--\(20\,\mathrm{keV}\),
quote experimental accuracy of \(0.27\%\) to \(0.5\%\), but
discrepancies with theory of order \(5\%\), due mainly to the
photoelectric cross sections. I take the \(5\%\) and \(10\%\) tolerances
from that theory-experiment spread, not from the much smaller
experimental precision, and I fixed them before doing the comparison.
Nothing is tuned.

The comparison is experiment against *ab initio* theory — Scofield's
Hartree–Slater calculation in XCOM, and Dirac–Hartree–Fock in FFAST —
not against an empirical table, so it is not circular. The motivating
range would have suppressed the signal by \(74\)--\(99\%\), which is far
outside a \(5\)--\(10\%\) spread. The bound also does not depend on the
motivating range: any minimum-phase \(\tau_c\) above \(48\)--\(69\,\mathrm{zs}\)
is excluded at those tolerances, provided the energy variable is no
smaller than the kinetic energy.

### 7. What if the missing X-rays just go somewhere else? And why does the sum rule matter?

That is the missing-flux loophole, and it is why the paper reports two
families of bounds rather than one.

Attenuation only counts photons removed. If the missing photoelectric
flux were diverted into some other, non-ionizing absorption, the total
attenuation could still match theory, but the ion or electron yield per
absorbed photon would drop. A cryogenic radiometer measures the incident
energy as heat. Kato, Sorokin and co-authors find that a gas-monitor
detector agrees with that radiometer at the few-percent level. That
closes diversion above about \(113\,\mathrm{zs}\) at a \(4\%\)
tolerance. If part of the flux is deleted and part is diverted, the
worst mixture is \(125\,\mathrm{zs}\). A \(47\,\mathrm{zs}\) silicon
photodiode bound exists but is conditional on a loss model, so I would
not lead with it. An earlier \(21\,\mathrm{zs}\) bound was withdrawn,
because it rested on a calibration-service statement, not on a
comparison with a prediction.

The sum rule is stronger than "maybe the strength is compensated." The
total absorption budget of an atom is fixed. A kernel with surviving
fraction at most \(1\) can only remove strength, so any payback has to
come from something *outside* the kernel. That is a second argument
against the minimum-phase reading as posed, not just a loophole. At the
bounds the missing budget is \(0.075\) electrons per silicon atom at
\(48\,\mathrm{zs}\) and \(0.40\) for argon at \(113\,\mathrm{zs}\). In
the motivating range it is \(0.74\)--\(1.65\) electrons per silicon
atom, comparable to the whole \(K\) shell, and silicon's measured
refractive index independently excludes that range. Separately, if the
strength were not paid back, argon's optical refractivity would change
elevenfold at the gas bound.

### 8. Why does hydrogen kill the simplest model? Isn't that just the proton-radius puzzle?

The model is an extra mode that an electron can hop into only at the
nucleus. After you renormalize it properly — subtract the infinities
that a point-like coupling produces in three dimensions — one free
parameter, \(\lambda\), is left. The coupling strength itself is already
fixed by the free-electron width, so that is the only dial.

Near the hydrogen levels there is a scale-free relation: the energy
shift times a propagator factor equals a fixed number,
about \(1.2\times 10^{4}\,\mathrm{eV}^2\) for the ground state. To keep
the shift small you have to make that factor huge, and the same factor
suppresses the delay. Natural choices of \(\lambda\) shift the
\(1S\) level by tens to hundreds of electron volts.

The shift has the same pattern as a change in the proton's size, so
electronic hydrogen alone cannot tell them apart. That is why muonic
hydrogen matters. The mode is assumed to be electron-specific, so a muon
does not see it, and the test is whether the proton radius from ordinary
hydrogen agrees with the radius from muonic hydrogen. The exclusion does
not depend on how the proton-radius puzzle is resolved. At an assumed
\(10\,\mathrm{kHz}\) tolerance you need \(|\lambda|\gtrsim 6.5\times 10^{11}\),
and under one part in ten billion of the delay survives. The actual
electronic-versus-muonic comparison allows about \(40\,\mathrm{kHz}\) at
two standard deviations, which is still
\(|\lambda|\gtrsim 1.7\times 10^{11}\) and under two parts in ten
billion. Even \(1\,\mathrm{meV}\) leaves under \(0.1\%\). The
\(\lambda\) that best reproduces the delay moves the spectrum by
electron volts. No value keeps both the levels and the delay.

This is a model-specific result, not a proof that no Hamiltonian exists.
A vertex away from the nucleus, extended form factors, several modes,
and a relativistic treatment were not calculated.

### 9. So what is actually still allowed?

Two principal readings survive the X-ray tests.

A global clock offset is allowed anywhere under the attoclock ceiling of
\(10.3\,\mathrm{as}\), assuming the delay transfers directly to
the laser-referenced offset. It has no cross-section signature and no
energy-dependent shape. It is a well-posed experiment, but no mechanism
is offered for why the lag relative to the field would be nonzero. The
2019 attoclock residual sits on the *advance* side, the wrong sign for a
delay, and must not be quoted as evidence for this reading. It is
consistent with an intensity systematic.

A phenomenological causal all-pass is also still allowed, because it
does not dim the cross section. The helium comparison excludes it
only in a window from \(8.9\,\mathrm{as}\) to \(1.2\,\mathrm{fs}\), not
in the motivating range. It would have an energy-dependent delay
that falls at high energy, which unfortunately looks a lot like ordinary
Wigner delay. Distinguishing it requires a same-pulse two-line keV scan
through the half-magnitude energy, after a calibrated subtraction of a
much larger, channel-specific atomic delay. Without that subtraction the
test is limited by theory uncertainty. And there is still no mechanism
for a *universal* amplitude zero. We treat this as a shape, not as a
derived model.

There is also a contrived two-population loophole — a large prompt
amplitude plus a tiny delayed tail — which I would not defend as
physics.

### 10. If the delay has not been seen, why is this a paper, and what would you still need to test?

It is a constraints paper, not a discovery paper. The useful claim is
that one natural causal reading of a universal release time is ruled out
at the zeptosecond level by existing absolute X-ray data, and that the
simplest microscopic model of an extra mode fails hydrogen spectroscopy
even after proper renormalization. Those are sharp, checkable
statements, with the assumptions written down.

To test what remains, two experiments are on the table. An improved
attoclock, with total uncertainty of \(0.213\,\mathrm{as}\) or better,
would bring the ceiling down to the lower edge of the motivating range
and test both remaining readings in magnitude; that is a factor of
\(30\) versus the present \(6.3\,\mathrm{as}\) residual uncertainty, and
it needs a much better intensity scale than the \(10\%\) demonstrated in
the source experiment. A two-line keV streaking scan through the
half-magnitude energy is the only discriminant of the all-pass *shape*,
but only after a calibrated atomic-delay subtraction at
\(75\)--\(107\,\mathrm{zs}\) accuracy, which does not yet exist at
\(5\)--\(13\,\mathrm{keV}\). Nondipole retardation at those energies is
still unquantified and would have to be modelled or removed by
angle-resolved measurement.

---

## 3. Glossary

About fifteen terms, in plain language. If a professor uses one of
these, this is what it means in this paper.

**Release time, or release delay (\(\tau_c\)).** The hypothesized waiting
time between a photon opening a bound electron and the electron actually
being released. *Universal* means the same time for every atom, shell,
and energy.

**Photoemission, or photoionization.** An electron being knocked out of
an atom by a photon. The *cross section* is the effective size of the
target for that process: a larger cross section means a brighter, more
probable signal. *Attenuation* is how much a beam is weakened as it
passes through a material.

**Attosecond and zeptosecond.** An attosecond is \(10^{-18}\) seconds; a
zeptosecond is \(10^{-21}\) seconds; \(1\,\mathrm{as}=1000\,\mathrm{zs}\).
Light crosses a hydrogen atom in \(177\,\mathrm{zs}\). The paper's X-ray
bounds are tens to about a hundred zeptoseconds; the motivating range is
a few hundred to nine hundred.

**Kernel.** A compact description of the extra waiting-time factor
applied to the usual photoemission amplitude. Different kernels are
different *readings* of the hypothesis (minimum-phase, all-pass, clock
offset).

**Causal.** The electron cannot leave before the photon arrives. In the
paper's language, the response is zero at negative times.

**Minimum-phase.** Among causal responses with a given dimming, the one
with the least lag. For a simple positive waiting-time pattern, dimming
and delay are locked together by the Hilbert (Kramers–Kronig) relation.
This is the reading the X-ray data exclude.

**All-pass.** A causal factor that changes timing but not volume
(\(|H|=1\)). Its delay is largest at low energy and falls at high
energy. It is not a positive waiting-time pattern, and the paper has no
mechanism for it.

**Clock offset, or pure delay.** A lag that is the same at every energy,
with no dimming. Like setting all the clocks late. Visible only relative
to an outside, field-defined zero.

**Hilbert relation, or Kramers–Kronig relation.** A standard theorem:
for a causal response, the phase (timing) and the log of the modulus
(dimming) determine each other. The physics is established; the paper's
claim is only that applying it to a *universal release kernel* appears
not to have been done before, and that claim is based only on literature
searches.

**Sum rule (Thomas–Reiche–Kuhn).** The atom's total absorption budget,
added up over all energies, is fixed. If strength is removed in one
place, it must reappear somewhere else.

**Tolerance, versus a confidence limit.** A tolerance is an assumed
allowed disagreement (for example \(5\%\)) used to turn a formula into a
number. It is not a statistical confidence level. That is why the paper
says "bounds at assumed tolerances, not confidence limits."

**Ab initio.** A calculation from first principles, not fitted to the
same measured cross sections being tested. The silicon bound uses this,
so it is not a circular comparison with an empirical table.

**Wigner delay.** The ordinary, channel-specific delay that already
exists in atomic physics from the electron scattering off the ion's
potential. It is usually a few to tens of attoseconds, and can be much
larger near special features. It is not the universal release time, and
it has to be subtracted before an all-pass shape could be claimed.

**Attoclock.** A strong-field experiment that uses a rotating laser
field as a clock hand, to read a timing offset in atomic hydrogen. The
paper's \(10.3\,\mathrm{as}\) ceiling comes from a reanalysis of
published data, under the assumption that a universal delay transfers
directly to that laser-referenced offset.

**Renormalization.** The honest treatment of a theory that gives
infinities, here a force that acts at a single point. You introduce a
tiny size, subtract the infinity, and see what finite leftover is still
free. In the contact model that leftover is one number, \(\lambda\).

**Contact coupling.** An interaction that acts only when the electron is
at the nucleus, like a hook with zero range. After renormalization, this
is the simplest microscopic model the paper tests, and hydrogen rules it
out within its assumptions.

**Diverted versus suppressed flux.** *Suppressed* means the absorption
itself is weaker, which attenuation would see. *Diverted* means the
photon is still absorbed, but not in a way that produces a photoelectron
or photoion, which a yield-versus-heat comparison would see.

---

## 4. What the paper does and does not claim

This working paper does not claim that a universal photoemission release
time has been observed, and it does not derive one from a deeper theory.
It tests a phenomenological hypothesis against causality and existing
absolute X-ray data. It finds that the most natural causal reading — a
simple, positive waiting-time pattern (minimum-phase) — would dim keV
photoabsorption far more than those data allow, and, within that kernel
class (minimum-phase, \(|H|\le 1\)), is excluded above about
\(48\)--\(69\,\mathrm{zs}\) if the missing flux is simply deleted,
above about \(113\,\mathrm{zs}\) if it is diverted, and above about
\(125\,\mathrm{zs}\) for any mixture, at stated assumed tolerances, not
confidence limits. A standard sum rule independently argues against that
reading, because the kernel can only remove absorption strength, and in
the motivating \(0.35\)--\(0.9\,\mathrm{as}\) range that missing strength
would also show up in refractive-index data. The simplest microscopic
model of an extra mode at the nucleus is excluded by hydrogen
spectroscopy for every value of its one free parameter, once it is
properly renormalized, within clearly stated assumptions. Published
"absolute" photoemission timings are anchored to theory that contains no
universal release term, so they cannot see a constant offset; a
reanalysis of the helium comparison excludes the all-pass only for
\(8.9\,\mathrm{as}\lesssim\tau_c\lesssim 1.2\,\mathrm{fs}\), not the
motivating range. Two narrower readings remain consistent with the
tests: a global clock offset under a \(10.3\,\mathrm{as}\) attoclock
ceiling, and a phenomenological all-pass shape with no known mechanism.
The original \(0.35\)--\(0.9\,\mathrm{as}\) interval is a motivation
from a statistically weak \(\mathrm{H}_2\) leftover, not evidence for a
delay and not a lower bound on a universal \(\tau_c\).
