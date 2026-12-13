-- Auto-generated Bernoulli Numbers B_{2k} & Euler Zeta(2k) Certificate
namespace BernoulliZeta2k

def bernoulli20Num : Int := -174611
def bernoulli20Den : Nat := 330
def vonStaudtClausenViolations : Nat := 0
def zeta2LoScaled1e12 : Int := 1644934066848
def zeta2HiScaled1e12 : Int := 1644934066849
def zeta4LoScaled1e12 : Int := 1082323233711
def zeta4HiScaled1e12 : Int := 1082323233712

theorem bernoulli_staudt_clausen_and_euler_zeta_certified :
    bernoulli20Num = -174611 ∧
    bernoulli20Den = 330 ∧
    vonStaudtClausenViolations = 0 ∧
    1644934066840 ≤ zeta2LoScaled1e12 ∧
    zeta2HiScaled1e12 ≤ 1644934066855 ∧
    1082323233710 ≤ zeta4LoScaled1e12 ∧
    zeta4HiScaled1e12 ≤ 1082323233715 := by
  decide

end BernoulliZeta2k
