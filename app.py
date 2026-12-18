import streamlit as st
import math
import time
import subprocess
import ctypes
import os

st.set_page_config(page_title="Moteur Primoriel V8 (C99) & Lean 4", layout="centered")

# 1. Compilation automatique du moteur C99 natif au démarrage du serveur
C_SOURCE = """
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define V8_PERIOD 9699690U
static uint8_t v8_mask[V8_PERIOD];
static int initialized = 0;

void init_v8(void) {
    if (initialized) return;
    memset(v8_mask, 1, V8_PERIOD);
    v8_mask[0] = 0;
    const uint32_t sp[8] = {2, 3, 5, 7, 11, 13, 17, 19};
    for (int i = 0; i < 8; i++) {
        for (uint32_t j = sp[i]; j < V8_PERIOD; j += sp[i]) {
            v8_mask[j] = 0;
        }
    }
    initialized = 1;
}

uint32_t sieve_v8_c99(uint32_t limit) {
    init_v8();
    uint8_t* buf = (uint8_t*)malloc(limit + 1);
    if (!buf) return 0;

    /* Copie ultra-rapide par blocs depuis l'anneau V8 pur (memcpy) */
    uint32_t pos = 0;
    while (pos <= limit) {
        uint32_t chunk = (limit + 1 - pos < V8_PERIOD) ? (limit + 1 - pos) : V8_PERIOD;
        memcpy(buf + pos, v8_mask, chunk);
        pos += chunk;
    }
    if (limit >= 1) buf[1] = 0;

    /* Restauration des 8 petits premiers uniquement dans la première période */
    const uint32_t sp[8] = {2, 3, 5, 7, 11, 13, 17, 19};
    for (int i = 0; i < 8; i++) {
        if (sp[i] <= limit) buf[sp[i]] = 1;
    }

    /* Crible uniquement à partir de p = 23 par pas impairs */
    for (uint32_t p = 23; p * p <= limit; p += 2) {
        if (buf[p]) {
            for (uint32_t j = p * p; j <= limit; j += 2 * p) {
                buf[j] = 0;
            }
        }
    }

    uint32_t count = 0;
    for (uint32_t i = 2; i <= limit; i++) {
        count += buf[i];
    }
    free(buf);
    return count;
}
"""

@st.cache_resource
def load_c99_engine():
    with open("v8_engine.c", "w") as f:
        f.write(C_SOURCE)
    subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "v8_engine.c", "-o", "libv8.so"], check=True)
    lib = ctypes.CDLL(os.path.abspath("libv8.so"))
    lib.sieve_v8_c99.argtypes = [ctypes.c_uint32]
    lib.sieve_v8_c99.restype = ctypes.c_uint32
    return lib

c_engine = load_c99_engine()

st.title("⚙️ Moteur Primoriel V₈ (C99 Natif) & Lean 4")
st.caption("Par Mohamed Ghali — Exécution C99 compilée en direct & Certificats formels Lean 4")

st.markdown("""
Cette démonstration exécute votre véritable moteur **C99 (`-O3`)** compilé sur le serveur et le compare à une approche standard, tout en générant des preuves formelles vérifiables dans **Lean 4**.
""")

# 2. Sélecteur de roue primorielle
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

# 3. Duel réel : Crible standard vs Moteur C99 Natif V8
st.subheader("⚡ Duel réel : Crible Standard vs Moteur C99 V₈")
bench_limit = st.select_slider(
    "Plage d'entiers à filtrer :",
    options=[1_000_000, 2_000_000, 5_000_000, 10_000_000],
    value=5_000_000
)

if st.button("🚀 Lancer le moteur C99 natif"):
    # Crible standard en Python
    t0 = time.perf_counter()
    sieve_std = bytearray(b"\x01") * (bench_limit + 1)
    sieve_std[0:2] = b"\x00\x00"
    for p in range(2, int(bench_limit**0.5) + 1):
        if sieve_std[p]:
            sieve_std[p*p : bench_limit + 1 : p] = b"\x00" * ((bench_limit - p*p) // p + 1)
    count_std = sum(sieve_std)
    t_std = (time.perf_counter() - t0) * 1000.0

    # Vrai moteur C99 V8 compilé avec GCC -O3
    t1 = time.perf_counter()
    count_c99 = c_engine.sieve_v8_c99(bench_limit)
    t_c99 = (time.perf_counter() - t1) * 1000.0

    speedup = t_std / max(t_c99, 0.01)

    b1, b2, b3 = st.columns(3)
    b1.metric("Crible Standard", f"{t_std:.2f} ms", "Sans roue V₈")
    b2.metric("Moteur C99 V₈", f"{t_c99:.2f} ms", f"⚡ {speedup:.1f}x plus rapide")
    b3.metric("Premiers trouvés", f"{count_c99:,}".replace(",", " "), "✅ Identique" if count_std == count_c99 else "❌ Erreur")

st.divider()

# 4. Testeur de symétrie miroir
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

# 5. Générateur de certificat Lean 4
st.subheader("🛡️ Générer le Certificat Lean 4 correspondant")
lean_code = f"""-- Certificat généré en direct par le moteur C99/Lean 4 de Mohamed Ghali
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
