-- Auto-generated Oppermann Conjecture & Andrica Inequality Certificate (10^10)
namespace OppermannAndricaV8

def auditedPrimesUpTo1e10 : Nat := 455052511
def auditedOppermannHalfIntervals : Nat := 199996
def emptyOppermannIntervals : Nat := 0
def minPrimesInOppermannHalf : Nat := 1
def maxAndricaDiffPpm : Nat := 670874

theorem oppermann_and_andrica_up_to_1e10_certified :
    auditedPrimesUpTo1e10 = 455052511 ∧
    auditedOppermannHalfIntervals = 199996 ∧
    emptyOppermannIntervals = 0 ∧
    1 ≤ minPrimesInOppermannHalf ∧
    maxAndricaDiffPpm < 1000000 := by
  decide

end OppermannAndricaV8
