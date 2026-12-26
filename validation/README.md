# validation: mesh bağımsızlık çalışması ve literatür karşılaştırması

Çözücü: `structural-bc-anderson` dalı, tutarlı yüz gradyanı ve ortak sınır kapanışıyla. Koşular 2026-12-26.
Rapor: `../report/main.pdf`. Hatalar hücre ve yüz merkezi değerlerinden ölçülür (`common/raw.py`), düğüm ortalamasından değil.

| Klasör | Vaka | Mesh'ler | Referans |
|---|---|---|---|
| `1_uniaxial/` | Tek eksenli çekme | L1-L3 düzgün, D1-D3 bozulmuş | kesin (düzgün gerilme) |
| `2_cantilever/` | Ankastre kiriş, L/H=5 | L1-L5 | Timoshenko, Q9 sonlu eleman |
| `3_plate_hole/` | Delikli plaka | W10_L1-L4, W40_L1-L4 | Kirsch, Q9 sonlu eleman |
| `4_lame_ring/` | İç basınçlı halka, b/a=2 | L1-L5 | Lamé |
| `5_convergence/` | Anderson derinliği, ν, iç tolerans | (1-4'ün ağları) | – |
| `6_checks/` | Gövde kuvveti, 1/4 süreç karşılaştırması | (1-4'ün ağları) | kesin |
| `7_ablation/` | Düzeltmelerin tek tek etkisi (Table 3), deneme derlemelerinin farkları | (1, 3, 4'ün ağları) | kesin |
| `9_mms_3d/` | 3B üretilmiş çözüm (`waves_disp`, `waves_mixed`, sıcaklıkla `thermal`), hidrostatik blok (`tank`), serbest genleşme (`expansion`) | H1-H4 düzgün, D1-D3 bozulmuş, T1-T4 dört yüzlü | kesin (`problems.py`) |
| `10_thermal_ring/` | Isıtılan halka, logaritmik sıcaklık | `4_lame_ring` mesh'leri | kesin |
| `11_experiment/` | Delikli çekme numunesi (3B), DIC ölçümüyle karşılaştırma; `data/` Tröger ve ark., CC BY 4.0 | L1-L4 | deney |
| `8_development/` | Geliştirme sırasındaki denemeler, eski çözücü sürümleriyle | – | – |

Her vakada: `make_mesh.py` (Salome kaynağı), `meshes/` (`.vog` + Salome için `.med`),
`<vaka>.vars`, `runs/<mesh>/` (log, `.vtu`, `status`), `results.csv`.

## Yeniden üretim
```
common/build_meshes.sh 4_lame_ring      # Salome -> .med, .vog
common/run_case.sh 4_lame_ring [L1 L2]  # bütün mesh'ler (ya da verilenler), her biri tek süreç, aynı anda
python3 common/analyse.py               # results.csv tabloları
9_mms_3d/run.sh [H1 T2]                 # 3B: bütün ya da verilen mesh'ler; .vars'ları problems.py yazar
python3 9_mms_3d/analyse.py             # 9_mms_3d/results.csv; edges.py: kenarlara uzaklığa göre
python3 10_thermal_ring/analyse.py; python3 9_mms_3d/expansion.py; python3 11_experiment/compare.py L4
python3 common/checks.py                # 6_checks
python3 common/convergence_study.py     # 5_convergence
python3 ../report/scripts/figures.py    # ../report/figures, 5_convergence/residuals.pdf
python3 ../report/scripts/figures3d.py; python3 ../report/scripts/figures_exp.py; python3 ../report/scripts/figures_more.py    # 3B, deney, hata haritaları
python3 common/fem_check.py             # Q9 sonlu eleman referans değerleri
```
Bütün koşuların listesi: `../RUNS.md` (`python3 common/index_runs.py`).
Bütünlük: `sha256sum -c SHA256SUMS` (repodaki dosyalar), `sha256sum -c SHA256SUMS_runs` (koşular ve `.med`; repoda yok). Yedek: `/mnt/d/PhD_yedek/FVM_structural_2026-12-26_duzeltilmis/`
