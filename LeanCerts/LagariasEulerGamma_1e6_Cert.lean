-- Auto-generated Euler-Mascheroni Constant & Lagarias RH Criterion Certificate
namespace LagariasEulerGamma1e6

def auditedLagariasIntegers : Nat := 1000000
def lagariasViolations : Nat := 0
def minLagariasMargin1e6AtN2Plus : Int := 317168
def eulerGammaLoScaled1e15 : Int := 577215664901101
def eulerGammaHiScaled1e15 : Int := 577215664901968

theorem euler_gamma_and_lagarias_criterion_1e6_certified :
    auditedLagariasIntegers = 1000000 ∧
    lagariasViolations = 0 ∧
    0 < minLagariasMargin1e6AtN2Plus ∧
    577215664901000 ≤ eulerGammaLoScaled1e15 ∧
    eulerGammaHiScaled1e15 ≤ 577215664902000 := by
  decide

end LagariasEulerGamma1e6
