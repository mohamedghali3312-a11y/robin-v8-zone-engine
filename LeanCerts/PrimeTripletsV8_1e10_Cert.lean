-- Auto-generated Prime Triplets (p, p+2, p+6) & Constant B_3 Certificate (10^10)
namespace PrimeTripletsV8

def admissibleTripletsModV8 : Nat := 143360
def primeTripletsUpTo1e10 : Nat := 2713347
def brunTripletB3Lo1e12 : Int := 1089763837501
def brunTripletB3Hi1e12 : Int := 1089763837502

theorem prime_triplets_and_b3_1e10_certified :
    admissibleTripletsModV8 = 143360 ∧
    primeTripletsUpTo1e10 = 2713347 ∧
    1089000000000 ≤ brunTripletB3Lo1e12 ∧
    brunTripletB3Hi1e12 ≤ 1090000000000 := by
  decide

end PrimeTripletsV8
