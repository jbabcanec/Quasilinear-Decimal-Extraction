# Reading a decimal window from the final direction of a rotation

**Experiment.** In a collision model à la Galperin, the direction of a
ray changes by a fixed angle and the number of collisions encodes π.
Here the desired output is the *small part left over* after rotating
towards a quarter turn. A signed sequence of jumps finds a terminal
ray. Its imaginary coordinate gives the decimal window. The integer
number of elementary turns need never be accumulated.

A second construction targets the same fractional phase through the
sensitivity of an arithmetic-geometric mean (AGM) to a very small
starting value. An identity for the difference of two sensitivities
eliminates the derivative calculations. It leaves one product, one
square root and additions and shifts per update.

| Construction | Work per pass | Live data plus arithmetic workspace |
| --- | ---: | ---: |
| Signed angular jumps | O(P M(P)) | O(P) bits |
| AGM sensitivity | O(M(P) log P) | O(P) bits |

Here P=Θ(N+G) for one-based decimal position N and binary guard G.
M(P) is the multiplication cost for P bits, with the usual same-order
division and square root costs. These are mathematical constructions
and small numerical checks. They make no claim of historical novelty,
priority or measured speed. The second bound matches the project's
[other AGM approaches](chud_agm.md). Starting close to a singularity
adds an initial stretch of iterations.

## 1. A direction instead of a count

Write n=N−1 and D=10^n. Use G≥8. For the rotation method assume

    D ≥ 2^(G+12).

The AGM method in Section 3 also covers smaller D. Take L to be the
largest positive integer congruent to 1 modulo 10 at most
√(D/2^(G+12)). Integer square root suffices. The congruence keeps
the jump size away from a long string of decimal zeros. Only
positivity, integrality and the upper bound enter the proof.

Set

    u = L/D,             α = atan u,             w = (D+iL)/√(D²+L²).

Thus w is a unit rotation through α. Its definition for computation
uses integers and a square root. For any integer K let the ray after
K clockwise turns from the vertical be

    z = i · conjugate(w)^K = exp(i r),             r = π/2 − K α.

The identity behind the method is

    Dπ = 2 K L + 2 D Im z + 2 K D (α−u) + 2 D (r−sin r).          (1)

The large first term disappears modulo one. The last two terms are
controlled by 0≤u−α≤u³/3 and |r−sin r|≤|r|³/6, elementary integral
bounds. Whenever |r|≤2u and 0≤K≤4D/L,

    |Dπ − 2 K L − 2 D Im z|
       ≤ (8/3)D u² + (8/3)D u³ < 4D u² ≤ 2^(−G−10).                (2)

In particular, there is no need to decide which side of the last
collision the ray lies on. Either sign of a sufficiently small r works.

### A reversible jump schedule

Set J=floor(log₂(D/L)), computable by integer comparison and shifts.
Repeatedly square w exactly J times to obtain the initial jump
q=exp(iψ₀), with ψ_j=2^(J−j) α. Start the state at i and multiply
it by conjugate(q) twice. For j=0,…,J do the following.

1. Choose σ=+1 for a nonnegative imaginary coordinate of the current
   state and σ=−1 otherwise.
2. Multiply the state by conjugate(q) for σ=+1, and by q for σ=−1.
3. Unless j=J replace q by (1+q)/|1+q|. This halves its angle.

Keep only the state and the current jump. In analysis alone the
sequence of signs would give

    K = 2·2^J + Σ_{j=0}^J σ_j 2^(J−j).

This lies between 1 and 4·2^J. The signs need neither storage nor
conversion to digits. The output uses only 2D times the imaginary
coordinate of the terminal state, reduced modulo one.

In exact arithmetic ψ₀ lies between 0.48 and 1 because 2^J u lies
in (1/2,1] and u≤1/4. After the two initial jumps, |r| is less than
0.62 and below 2ψ₀. When |r|≤2ψ_j, a jump of size ψ_j toward zero
leaves |r|≤ψ_j. Thus |r|≤α at the end. This explains why running the
angle ladder backwards avoids storing all the earlier powers.

### Robustness to uncertain signs

The following deliberately loose precision budget avoids a separation
assumption on the signs. Let ℓ(x)=ceil(log₂ x) for positive x and put

    W = ℓ(D) + G + 2J + ℓ(J+3) + 18,          τ = 2^(−W).

Round each complex product, the initial normalization and each
half-angle normalization to Euclidean error at most τ relative to
the exact operation on its supplied inputs. For example, round each
component to the nearest multiple of τ. To normalize a nonzero dyadic
pair (a,b), the unsigned scaled components are square roots of the
rationals 2^(2W) a²/(a²+b²) and 2^(2W) b²/(a²+b²). Integer square
root of each rational's floor, followed by an exact midpoint comparison
and restoring the signs, implements this rounding without trigonometry.

During squaring the jump error e grows to at most 3e+τ while e≤1.
It therefore stays below 2·3^J τ. For nonzero vectors x,y,

    |x/|x| − y/|y|| ≤ |x−y| / √(|x| |y|).

This follows by expanding squares. Throughout the descent
|1+exp(iψ_j)|=2cos(ψ_j/2)≥7/4. Its rounded counterpart stays above
3/2 by induction. The normalization contracts the input error by a
factor at most 2/3, before rounding. The jump error remains below
5·3^J τ.

Compare the computed state with an exact ray following **the very
same signs**, even if those signs differ from an exact greedy run.
Each state update adds at most 11·3^J τ to the error while the
previous error is ≤1. There are J+3 such updates, so

    E = 11(J+3)3^J τ,                 D E ≤ 11·2^(−G−18).

These bounds close both inductions. If a sign is wrong, the exact ray
has |sin r|≤E and hence |r|≤2E on the interval |r|≤π/2. The jump
then leaves |r|≤ψ_j+2E. The same bound holds for a correct sign when
|r|≤2ψ_j+2E before the jump. All these angles stay inside (−π/2,π/2).
The final |r| is at most α+2E≤2u.

Equation (2) plus the extra 2DE in extracting the imaginary coordinate
gives a circular error below **2^(−G−9)**. The last operation can
reduce the signed dyadic numerator 2D·Im(2^W z_rounded) modulo 2^W
with a nonnegative remainder. There are O(P) operations on O(P)-bit
numbers and a constant number of live complex values. The dependence
on P of each arithmetic operation is substantial.

## 2. What quantity would skip the jumps?

The count as a real number, before rounding to an endpoint, is
R=π/(2α). The target can also be obtained as the fractional part
of 2L times the fractional part of R. Indeed

    0 ≤ 2LR − Dπ = Dπ(u/α−1) ≤ 2D u²,

using α≥u(1−u²/3). This suggests finding the phase of R directly.
The next method replaces R by D/L times a ratio derived from a
different positive real dynamical system. It is a separate shortcut
to the target of (1). It does not simulate a long trajectory in
constant time.

## 3. A singular AGM as a phase sensor

Choose

    P = ℓ(D)+G+16,        h = ceil((P+ℓ(P+2))/2),       b = 2^(−h).

Let M=AGM(1,b) and let σ=b M′(b)/M(b), a logarithmic derivative.
We use the following identity and bound.

    M/σ = (π/2)/(1−ε),            0 < ε < 2^(−P).                (3)

The logarithm in this analysis is natural. No logarithm, angle or π
constant is needed to compute the ratio.

### Integral proof

For positive a,b set

    I(a,b) = ∫₀^∞ dx / √((x²+a²)(x²+b²)).

Substitution z=x−ab/x gives the integral over the whole real line
with denominator √((z²+(a+b)²)(z²+4ab)). By evenness and scaling,

    I(a,b) = I((a+b)/2,√(ab)).

Iteration and I(M,M)=π/(2M) give Gauss's formula. Inverting the
integration variable yields

    H(b) = π/(2M) = ∫₀^∞ dx / √((1+x²)(1+b²x²)).

Differentiation is valid under the integral on every compact positive
interval of b by integrable domination. Compare −bH′(b) with the
integral of b²x/(1+b²x²)^(3/2), which equals one. The difference is

    ε = 1+bH′(b)
      = b² ∫₀^∞ x (1−x/√(1+x²))/(1+b²x²)^(3/2) dx.

For 0<x<1 bound the numerator by x. For x≥1 bound it by 1/(2x)
by rationalizing the difference. Split at 1/b and on the last
interval use (1+b²x²)^(3/2)≥b³x³. This gives

    0 < ε ≤ b² (1/2 + log(1/b)/2 + 1/6)
          < 2^(−2h)(1+h/2) ≤ 2^(−P).

Since σ=−bH′/H=(1−ε)/H, this proves (3). Also H≤2+log(1/b)≤h+2
by splitting at 1 and 1/b. In particular σ≥1/(2(h+2)).

Equation (3) makes D M/(L σ) an approximation to the real turn count,
since Dπ/(2L) differs from R only by the small angular error in
Section 2. For the actual certificate it is simpler to compare
2D M/σ directly with Dπ. The error is below 8D·2^(−P), with **no
restriction on D**.

### Eliminate the derivatives

Start at a₀=1, b₀=b, then use a_(j+1)=(a_j+b_j)/2 and
b_(j+1)=√(a_j b_j). Let s_j and t_j be the sensitivities of a_j
and b_j respectively, meaning derivatives of their logarithms with
respect to log b. Initially s₀=0 and t₀=1. Differentiation gives

    s_(j+1) = (a_j s_j + b_j t_j)/(a_j+b_j),
    t_(j+1) = (s_j+t_j)/2.

The exact sensitivity σ lies in [s_j,t_j]. For example, multiply
the original b by exp(δ) and bound the relative change of the AGM
between the smaller and larger relative changes of its two inputs at
step j. This uses monotonicity and homogeneity. Differentiate at δ=0.
The ordering follows from the next identity.

Put U_j=a_j², V_j=b_j², d_j=U_j−V_j. We have

    t_(j+1)−s_(j+1) = (a_j−b_j)/(2(a_j+b_j)) · (t_j−s_j),
    d_(j+1) = (a_j−b_j)²/4,
    t_j−s_j = 2^j d_j/(1−b²).

The last equality follows by division of the two recurrences and
the initial values. Therefore C_j=(1−b²)t_j needs only a subtraction
per step. All the working equations can be written

    U₀=1,          V₀=b²,                  C₀=1−b²,
    C_(j+1) = C_j − 2^(j−1)(U_j−V_j),
    V_(j+1) = √(U_j V_j),
    U_(j+1) = (U_j+V_j+2 V_(j+1))/4.

The limits give A=(1−b²)M and C=(1−b²)σ with A/C=M/σ. In the
notation of the [Chudnovsky AGM](chud_agm.md), the weighted difference
update has the same form after its first step. The starting values
and the small-parameter error justification differ.

## 4. Precision, modular phase and cost

Let r_j=b_j/a_j. Then

    r_(j+1) = 2√r_j/(1+r_j) ≥ √r_j,
    1−r_(j+1) = (1−√r_j)²/(1+r_j) ≤ (1−r_j)².

After k=ℓ(h) steps r_k≥1/2. After k+v steps 1−r_(k+v)≤2^(−2^v).
Consequently

    |A−(1−b²)a_j| ≤ 1−r_j,
    |C−C_j| ≤ 2^j d_j ≤ 2^(j+1)(1−r_j).

Use

    T=P+2ℓ(h+2)+8,           j=k+ℓ(T+1)+1.

Then 1−r_j≤2^(−2(T+1)), and j+2≤T for P≥24. Both truncation
errors are below 2^(−T−1).

One sufficient arithmetic schedule is to round positive operations
on the two squared means to relative error at most η=2^(−W), where

    W=T+j+ℓ(j+2)+8.

The tiny initial V₀ must be represented exactly. Keep C as a signed
dyadic with exact shifts, additions and subtractions. There is no
need to differentiate rounded operations. The positive means update
is monotone and homogeneous of degree one in (U,V). A rounded product
and square root, two additions and exact binary shifts introduce at
most three successive factors 1±η along any path in this update
(the product error is attenuated by the square root). More explicitly,
form (U+V)/2 separately, round √(U V), then average those results.
After i steps the relative errors are bounded by 6iη since the
multiplicative bounds are (1±η)^(3i). The absolute errors obey the
same bound since the exact squared means do not exceed one.

The total rounding error in C_j is at most
Σ_{i<j} 12iη·2^(i−1) ≤ 6j·2^j η. The final rounded √U_j and exact
multiplication by 1−b² also cost less than 2^(−T−1) absolute error.
These operations require O(P) bits for exponents and significands
together, even when exact dyadic differences are aligned, since
all input exponents have magnitude O(h+W). We thus have approximants
Â,Ĉ within 2^(−T) of A,C. From C≥1/(4(h+2)), Ĉ≥1/(8(h+2)) and A≤1,

    |Â/Ĉ−A/C| ≤ 40(h+2)² · 2^(−T).

Combining with (3) shows that 2D Â/Ĉ is within 2^(−G−9) of Dπ.

Scale Â,Ĉ to integers X,Y by the same binary shift. For a position
where the rotation parameters apply one can use its L. Otherwise
choose any positive L, for example 11. Extract the two phases by

    r = D X mod (L Y),          f = (2r mod Y)/Y.

The first reduction discards the whole turn count in the approximation
D X/(L Y). The second keeps the fractional part after the factor 2L.
Thus f is the fractional part of 2D Â/Ĉ. No full quotient for Dπ
is needed. For long positions the chosen L and D/L each have roughly
half the decimal length of D at fixed G.

The singular start takes O(log P) steps to move the ratio above 1/2,
then O(log P) further steps for precision. Each step costs O(M(P)).
The final two remainders and constructing 10^n by repeated squaring
fit that bound under the usual geometric-summation assumptions. Live
operands fit O(P) bits plus library workspace. With M(P)=O(P log P)
and G=O(log N), this is O(N log² N) per pass. The common mean enters
the phase at full scale. Rapid decrease of d_j alone does not justify
decreasing the precision of the means.

## 5. Certificate and small checks

For either construction let f be the computed fraction in [0,1).
Take c=10¹² and r the fractional part of c f. Accept floor(c f),
zero-padded to 12 places, only when

    min(r,1−r) > c · 2^(−G−9).

This tests the circular error interval including possible wrap at
zero. Integer products and comparisons suffice for rational f.
Otherwise one may raise G and repeat, switching to the AGM if the
rotation threshold ceases to hold. The work bounds count one pass.

A small mpmath experiment used G=64. In the rotation it rounded the
real and imaginary components after every operation to the indicated
grid. In the AGM it used higher precision throughout and rounded the
two final integers on a common grid of W+2h+8 fractional bits. The
checks used an additional 128 bits beyond the larger working precision
for the reference arithmetic. The error columns show floor(−log₂ of
the circular error) relative to the reference shifted π.

| Position | Signed jump decisions | Rotation bits | AGM updates | AGM bits | 12 digits |
| ---: | ---: | ---: | ---: | ---: | --- |
| 1 | — | — | 14 | 82 | 141592653589 |
| 10 | — | — | 15 | 82 | 589793238462 |
| 33 | 92 | 75 | 16 | 82 | 288419716939 |
| 101 | 205 | 75 | 18 | 81 | 821480865132 |
| 256 | 462 | 75 | 20 | 81 | 566923460348 |
| 512 | 887 | 75 | 22 | 82 | 406566430860 |
| 1,000 | 1,698 | 75 | 24 | 82 | 938095257201 |

These checks exercise the phase and normalization identities. They do
not validate a native implementation of the relative-error schedule or
benchmark either method. The attraction of the rotation is that its
terminal observable has a direct decimal meaning even with ambiguous
near-zero decisions. The cost of generating the direction remains the
obstacle.
