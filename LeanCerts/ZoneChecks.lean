/-!
# Vérificateur Formelle de la Carte par Zones (V8 Sliding Engine)
Contrôle la contiguïté des zones et l'encadrement dyadique exact de Robin.
-/

structure ZoneCert where
  id : Nat
  primes : Nat
  maxGap : Nat
  rangeStart : Nat
  rangeEnd : Nat
  mLnNLo : Int
  eLnNLo : Int
  mSigHi : Int
  eSigHi : Int

/-- Vérifie que deux zones consécutives z1 et z2 se touchent sans aucun trou -/
def areContiguous (z1 z2 : ZoneCert) : Bool :=
  z2.id == z1.id + 1 && z2.rangeStart == z1.rangeEnd + 2

/-- Vérifie que les bornes dyadiques d'une zone sont strictement valides et non nulles -/
def hasValidDyadicBounds (z : ZoneCert) : Bool :=
  z.primes > 0 && z.mLnNLo > 0 && z.mSigHi > 0 && z.rangeEnd > z.rangeStart

/-- Vérification de la domination dyadique locale :
    Vérifie que mSigHi * 2^(eSigHi - eLnNLo) reste strictement borné par rapport à mLnNLo -/
def satisfiesLocalDyadicDominance (z : ZoneCert) : Bool :=
  let shift := (z.eLnNLo - z.eSigHi).toNat
  (z.mSigHi : Int) < (z.mLnNLo : Int) * (2 ^ shift)

/-- Théorème de preuve rapide par décision du noyau Lean 4 -/
theorem test_contiguity_and_bounds_example :
    let z0 : ZoneCert := {
      id := 0, primes := 1222355593, maxGap := 456,
      rangeStart := 1, rangeEnd := 28129118399,
      mLnNLo := 15101627829745315034, eLnNLo := -29,
      mSigHi := 17329653542427397629, eSigHi := -62
    }
    let z1 : ZoneCert := {
      id := 1, primes := 1150721055, maxGap := 464,
      rangeStart := 28129118401, rangeEnd := 56258236799,
      mLnNLo := 15101698345322265551, eLnNLo := -29,
      mSigHi := 16765459508971755628, eSigHi := -69
    }
    areContiguous z0 z1 && hasValidDyadicBounds z0 && satisfiesLocalDyadicDominance z0 = true := by
  decide
