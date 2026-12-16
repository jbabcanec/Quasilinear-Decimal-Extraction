import BBP.Reconstruction
import BBP.Certificate
import BBP.CostBalance
import BBP.Guard
import BBP.Series
import BBP.Pipeline
import BBP.Block
import BBP.BBPIdentity
import BBP.Denominator
import BBP.CostModel
import BBP.RealSeries
import BBP.Trees
import BBP.BlockAlg
import BBP.Family
import BBP.Extract
import BBP.BlockCost
import BBP.FamilyCost
import BBP.PassCost
import BBP.Regime
import BBP.RegimeBlock
import BBP.Complexity
import BBP.ComplexityReal
import BBP.Factor
import BBP.Sieve
import BBP.FactorGroup
import BBP.FactorValid
import BBP.Incidence
import BBP.SieveCost
import BBP.FactorCost
import BBP.FactorRegime
import BBP.Main

/-!
Lean development for certified decimal digit extraction of pi.

`BBP.Main` states the two end results for the program `certifiedExtract`:
`certifiedExtract_correct` (the returned digits are those of pi, for every
position and with no hypothesis) and `certifiedExtract_isBigO` (its cost is
`O(N log^(5/2) N)` in the bit-cost model of `BBP.CostModel` and `BBP.Factor`,
assuming an exponent-eight rational-approximation bound for pi).

README.md states the cost model, the hypothesis, and what is not formalized.
-/
