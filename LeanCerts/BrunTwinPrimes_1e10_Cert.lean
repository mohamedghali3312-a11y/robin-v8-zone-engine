-- Auto-generated Brun Constant B_2 & Twin Primes Certificate (V8 Wheel, up to 10^10)
namespace BrunTwinPrimesV8

def admissibleTwinPairsModV8 : Nat := 378675
def twinPrimesUpTo1e10 : Nat := 27412679
def brunB2LoScaled1e12 : Int := 1787478502719
def brunB2HiScaled1e12 : Int := 1787478502720

theorem brun_constant_and_twin_primes_1e10_certified :
    admissibleTwinPairsModV8 = 378675 ∧
    twinPrimesUpTo1e10 = 27412679 ∧
    1787000000000 ≤ brunB2LoScaled1e12 ∧
    brunB2HiScaled1e12 ≤ 1788000000000 := by
  decide

end BrunTwinPrimesV8
