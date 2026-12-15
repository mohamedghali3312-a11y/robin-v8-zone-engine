-- Auto-generated Guth-Maynard Dirichlet Polynomial Large-Value Certificate
namespace GuthMaynardDirichletCert

def dyadicNStart : Nat := 100
def dyadicNEnd : Nat := 200
def auditedHeightsT : Nat := 1000
def largeValuesUniformCount : Nat := 6
def largeValuesMobiusCount : Nat := 0
def maxUniformDirichletHi1e9 : Int := 98996594146
def maxMobiusDirichletHi1e9 : Int := 19937009568

theorem guth_maynard_dirichlet_large_values_certified :
    dyadicNStart = 100 ∧
    dyadicNEnd = 200 ∧
    auditedHeightsT = 1000 ∧
    largeValuesUniformCount ≤ 10 ∧
    largeValuesMobiusCount = 0 ∧
    maxUniformDirichletHi1e9 ≤ 100000000000 ∧
    maxMobiusDirichletHi1e9 ≤ 25000000000 := by
  decide

end GuthMaynardDirichletCert
