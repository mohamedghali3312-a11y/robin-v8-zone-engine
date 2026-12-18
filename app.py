import streamlit as st
import math
import time

st.set_page_config(page_title="Moteur Primoriel V8 & Certificats Lean 4", layout="centered")

st.title("⚙️ Roue Primorielle V₈ & Vérification Formelle Lean 4")
st.caption("Par Mohamed Ghali — Démonstrateur interactif de réduction d'espace et de symétrie miroir")

st.markdown("""
Cet outil illustre comment les **roues primorielles** ($V_n = \\prod_{i=1}^n p_i$) et la **symétrie miroir** 
($\\gcd(V, r) = 1 \\iff \\gcd(V, V - r) = 1$) éliminent plus de **82,9 %** des calculs inutiles avant exécution en C99.
""")

# 1. Choix de la roue primorielle
wheel_choice = st.selectbox(
    "Choisissez la roue primorielle Vₙ :",
    options=[
        ("V₃ = 30 (2 × 3 × 5)", [2, 3, 5]),
        ("V₄ = 210 (2 × 3 × 5 × 7)", [2, 3, 5, 7]),
        ("V₅ = 2 310 (jusqu'à 11)", [2, 3, 5, 7, 11]),
        ("V₆ = 30 030 (jusqu'à 13)", [2, 3, 5, 7, 11, 13]),
        ("V₈ = 9 699 690 (jusqu'à 19 — Mode Cache L2)", [2, 3, 5, 7, 11, 13, 17, 19]),
    ],
    index=4,
    format_func=lambda x: x[0]
)

primes = wheel_choice[1]
V = math.prod(primes)
phi_V = math.prod([p - 1 for p in primes])
reduction_pct = (1.0 - (phi_V / V)) * 100.0

col1, col2, col3 = st.columns(3)
col1.metric("Période Vₙ", f"{V:,}".replace(",", " "))
col2.metric("Candidats φ(Vₙ)", f"{phi_V:,}".replace(",", " "))
col3.metric("Entiers éliminés", f"{reduction_pct:.2f} %")

st.divider()

# 2. Chronomètre comparatif en direct : Crible classique vs Pré-filtrage Roue V8
st.subheader("⏱️ Benchmark en direct : Crible Classique vs Roue V₈")
bench_limit = st.select_slider(
    "Plage d'entiers à filtrer :",
    options=[100_000, 500_000, 1_000_000, 2_000_000],
    value=1_000_000
)

if st.button("🚀 Lancer le duel de performance"):
    # Méthode 1 : Crible d'Ératosthène classique (tous les entiers)
    t0 = time.perf_counter()
    sieve_classic = bytearray(b"\x01") * (bench_limit + 1)
    sieve_classic[0:2] = b"\x00\x00"
    for p in range(2, int(bench_limit**0.5) + 1):
        if sieve_classic[p]:
            sieve_classic[p*p : bench_limit + 1 : p] = b"\x00" * ((bench_limit - p*p) // p + 1)
    count_classic = sum(sieve_classic)
    t_classic = (time.perf_counter() - t0) * 1000.0

    # Méthode 2 : Pré-filtrage par petits facteurs V8 (élimination immédiate des multiples <= 19)
    t1 = time.perf_counter()
    sieve_v8 = bytearray(b"\x01") * (bench_limit + 1)
    sieve_v8[0:2] = b"\x00\x00"
    small_primes = [2, 3, 5, 7, 11, 13, 17, 19]
    for sp in small_primes:
        sieve_v8[sp*2 : bench_limit + 1 : sp] = b"\x00" * ((bench_limit - sp*2) // sp + 1)
    survivors_v8 = sum(sieve_v8)
    for p in range(23, int(bench_limit**0.5) + 1, 2):
        if sieve_v8[p]:
            sieve_v8[p*p : bench_limit + 1 : 2*p] = b"\x00" * ((bench_limit - p*p) // (2*p) + 1)
    count_v8 = sum(sieve_v8)
    t_v8 = (time.perf_counter() - t1) * 1000.0

    b1, b2, b3 = st.columns(3)
    b1.metric("Crible Classique", f"{t_classic:.2f} ms", f"{bench_limit:,} cases".replace(",", " "))
    b2.metric("Approche Roue V₈", f"{t_v8:.2f} ms", f"Seulement {survivors_v8:,} survivants".replace(",", " "))
    b3.metric("Nombres premiers trouvés", f"{count_v8:,}".replace(",", " "), "✅ Identique" if count_classic == count_v8 else "❌ Erreur")

st.divider()

# 3. Test interactif de la symétrie miroir
st.subheader("🪞 Testeur de Symétrie Miroir (r ↔ V - r)")
r_input = st.number_input(
    f"Entrez un résidu r entre 1 et {V - 1} :",
    min_value=1,
    max_value=V - 1,
    value=min(23, V - 1),
    step=1
)

mirror_r = V - r_input
is_coprime_r = (math.gcd(V, r_input) == 1)
is_coprime_mirror = (math.gcd(V, mirror_r) == 1)

c1, c2 = st.columns(2)
with c1:
    st.info(f"**Résidu r = {r_input}**\n\nCopremier avec V : {'✅ OUI' if is_coprime_r else '❌ NON'}")
with c2:
    st.info(f"**Miroir V - r = {mirror_r}**\n\nCopremier avec V : {'✅ OUI' if is_coprime_mirror else '❌ NON'}")

st.success(f"**Invariance confirmée :** gcd({V}, {r_input}) = {math.gcd(V, r_input)} = gcd({V}, {mirror_r}).")

st.divider()

# 4. Générateur de certificat Lean 4 à la volée
st.subheader("🛡️ Générer le Certificat Lean 4 correspondant")
lean_code = f"""-- Certificat généré en direct par le démonstrateur de Mohamed Ghali
namespace MirrorCertificate

def V : Nat := {V}
def r : Nat := {r_input}
def mirror_r : Nat := V - r

theorem mirror_symmetry_verified :
    Nat.gcd V r = Nat.gcd V mirror_r ∧
    (Nat.Coprime V r ↔ Nat.Coprime V mirror_r) := by
  decide

end MirrorCertificate
"""
st.code(lean_code, language="lean")
st.download_button(
    label="📥 Télécharger ce certificat (.lean)",
    data=lean_code,
    file_name=f"MirrorCert_V{len(primes)}_r{r_input}.lean",
    mime="text/plain"
)
