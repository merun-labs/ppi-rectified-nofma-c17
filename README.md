# ppi-rectified-nofma-c17 (ZND-28)

**FMA-Free Prediction-Powered Inference (`PPI++`) in ISO C17 with `Z3`-Verified Conservative Fixed-Point Bounds**

[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![Paper: CC BY 4.0](https://img.shields.io/badge/Papers-CC%20BY%204.0-lightgrey.svg)](paper/)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0009--8291--4263-A6CE39.svg)](https://orcid.org/0009-0009-8291-4263)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25451749.svg)](https://doi.org/10.5281/zenodo.25451749)

Companion zero-dependency ISO C17 + Python/Z3 artifact for **ZND-28**:
- English Preprint (`CC BY 4.0`): [ZND-28_FMAFree_PPIpp_ZeroFP_Q16_Z3_EN.pdf](paper/ZND-28_FMAFree_PPIpp_ZeroFP_Q16_Z3_EN.pdf)
- Edição em Português (`CC BY 4.0`): [ZND-28_PPIpp_Sem_FMA_ZeroFP_Q16_Z3_PT-BR.pdf](paper/ZND-28_PPIpp_Sem_FMA_ZeroFP_Q16_Z3_PT-BR.pdf)

---

## Verified Key Results (`v1.0.0`, Dual-Silicon Bare-Metal)

1. **Five Machine-Checked `Z3 5.5.0` SMT Proofs (`verify_ppi_z3.py`, `431.7 ms`):**
   - `PROOF_1_NAIVE_INT32_SS_OVERFLOW`: `SAT` witness (`d1=53797`, `d2=65488` → wrapped `-1407139239`)
   - `PROOF_2_INT64_ACCUM_NO_OVERFLOW`: `UNSAT` ($N \le 65{,}536$, $|x_i| \le 4096$, Pass-1 $\le 2^{44}$, Pass-2 $\le 2^{60}$)
   - `PROOF_3_CEIL_MAG_UPPER_BOUND`: `UNSAT` ($2^{32}$ `QF_BV`: $16\cdot\lfloor(|d|+15)/16\rfloor \ge |d|$)
   - `PROOF_4_SCALE256_AND_MULQ16_CEIL`: `UNSAT` (overflow-free exact ceiling scaling without 128-bit types)
   - `PROOF_5_LAMBDA_AND_ISQRT_CEIL`: `UNSAT` (safe $\lambda_{\mathrm{q16}} \in [0, 65536]$, $\operatorname{Var}(f)=0 \Rightarrow \lambda=0$, exact `isqrt64_ceil`)
2. **Zero-FP Static Assembly Audit (`ISA Gate v1.2`, Dual-Compiler):**
   - Dedicated Zero-FP TU `ppi_q16_tu.c`: **`0 FP / 0 FMA / 0 CHK / 0 ABI XMM / 0 EVEX`** across 100% of symbols on both **MSVC 19.50** and **GCC 15.2.0**
   - All $O(N)$ hot-path accumulators + `ppi_isqrt64_ceil_api`: **`0 DIV` (`9/9 PASS` MSVC, `5/5 PASS` GCC)**
   - Hardware `DIV` confined strictly to $O(1)$ finalizer `ppi_q16_estimate_api` (`8` scalar divisions per `65,536`-element batch)
3. **Dual-Silicon Empirical Validation (`results/win_zen2_v10.txt` + `results/linux_arrow_lake_v10.txt`):**
   - **Layer 1 (Cross-OS Bit-Identity):** **`PURE_PPI_FNV64=0xb1eddaad816e4c50`** + `0/2,000` inclusion violations (`max_hw_pad=1.01e-4`), **100% bit-identical** across Windows MSVC & Linux GCC (as are all `5/5` Layer 2 `Q16_FNV64` hashes)
   - **Layer 2 (Monte Carlo, `25,000` trials, $n=200, N=2000$):** Naive Imputation collapses to **`0.00%`** under bias; `PPI-Q16` holds **`94.34%–95.08%`** coverage with **`0/25,000` inclusion violations**, shrinking CI width to **`0.357x` (`7.84x` effective label gain at $R^2=0.96$)**
   - **Layer 3 (Pathology Suite, $+10^8$ offset, `NaN`/`Inf`, `Var=0`):** Naive one-pass `FP64` yields **`51.6%` `NaN`** and **`46.2%`** coverage; `ppi_fp64_safe` yields **`0%` `NaN`** and **`94.9%`** coverage (Fisher $p = 9.42\times 10^{-141}$), failing closed (`status=-2`) on `NaN`/`Inf`
   - **Layer 4 (ABBA Perf, $n=512, N=65{,}536, r=15$, Core 2):**
     - **Windows 11 / AMD Zen 2 / MSVC 19.50:** `0.980x` (`[0.927, 0.989]`, `646.8` vs. `665.0 M elems/s`, `rIQR=4.65% [PASS]`, $p=0.0637$)
     - **Linux 7.0 / Intel Core Ultra 9 275HX / GCC 15.2.0:** **`1.156x`** (`[1.154, 1.157]`, **`1,443.9`** vs. `1,249.2 M elems/s`, **`rIQR=0.20% [PASS]`**, Wilcoxon $p=6.10\times 10^{-5}$, Cliff $\delta=+0.96$)

---

## Reproducing Locally

```bat
REM Windows (MSVC Developer Command Prompt)
build_msvc.bat
python verify_ppi_z3.py
```

```bash
# Linux / macOS (GCC / Clang)
make test
make prove
```

---

## Author & Disclosure

- **Author:** R. Morbeck — Merun Labs, Brasília, DF, Brazil ([ORCID 0009-0009-8291-4263](https://orcid.org/0009-0009-8291-4263))
- **AI Assistance Disclosure:** AI coding and editorial assistants were used for boilerplate drafting, LaTeX typesetting, and review checklists; all mathematical proofs, Z3 SMT runs, static disassembly audits, and dual-silicon bare-metal benchmarks were executed and verified deterministically on local hardware.
