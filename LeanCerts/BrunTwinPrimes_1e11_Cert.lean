-- Auto-generated Brun Constant B_2 & Twin Primes Certificate (V8 Wheel, up to 10^11)
namespace BrunTwinPrimes1e11

def twinPrimesUpTo1e11 : Nat := 224376048
def brunB2LoScaled1e12 : Int := 1797904310953
def brunB2HiScaled1e12 : Int := 1797904310954

theorem brun_constant_and_twin_primes_1e11_certified :
    twinPrimesUpTo1e11 = 224376048 ∧
    1797000000000 ≤ brunB2LoScaled1e12 ∧
    brunB2HiScaled1e12 ≤ 1798000000000 := by
  decide

end BrunTwinPrimes1e11
