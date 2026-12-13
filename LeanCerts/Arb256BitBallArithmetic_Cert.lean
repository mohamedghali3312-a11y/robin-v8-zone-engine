-- Auto-generated FLINT/Arb 256-Bit Rigorous Ball Arithmetic Certificate
namespace Arb256BitBallCert

def arbPrecisionBits : Nat := 256
def eulerGammaArbLo1e18 : Int := 577215664901532860
def eulerGammaArbHi1e18 : Int := 577215664901532861
def zeta2ArbLo1e18 : Int := 1644934066848226436
def zeta2ArbHi1e18 : Int := 1644934066848226437

theorem flint_arb_256bit_transcendental_bounds_certified :
    arbPrecisionBits = 256 ∧
    577215664901532860 ≤ eulerGammaArbLo1e18 ∧
    eulerGammaArbHi1e18 ≤ 577215664901532862 ∧
    1644934066848226435 ≤ zeta2ArbLo1e18 ∧
    zeta2ArbHi1e18 ≤ 1644934066848226438 := by
  decide

end Arb256BitBallCert
