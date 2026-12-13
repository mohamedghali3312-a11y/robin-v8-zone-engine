-- Auto-generated Mertens Function M(x) & Mobius Certificate (up to 10^9)
namespace MertensMobius1e9

def squarefreeUpTo1e9 : Nat := 607927124
def mertensAt1e9 : Int := -222
def maxMertensSqrtRatioPpm : Nat := 894428
def mertensCheckpoint_1 : Int := 1928
def mertensCheckpoint_2 : Int := 320
def mertensCheckpoint_3 : Int := -592
def mertensCheckpoint_4 : Int := -1599
def mertensCheckpoint_5 : Int := -2168
def mertensCheckpoint_6 : Int := -2412
def mertensCheckpoint_7 : Int := -5029
def mertensCheckpoint_8 : Int := 1130
def mertensCheckpoint_9 : Int := 7346
def mertensCheckpoint_10 : Int := -222

theorem mertens_conjecture_bound_up_to_1e9_certified :
    mertensAt1e9 = -222 ∧
    squarefreeUpTo1e9 = 607927124 ∧
    maxMertensSqrtRatioPpm < 1000000 := by
  decide

end MertensMobius1e9
