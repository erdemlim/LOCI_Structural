# report: türetim ve doğrulama raporu (İngilizce)

`main.pdf` derlenmiş belge, `main.tex` + `sections/` kaynak.

| Klasör | İçerik |
|---|---|
| `sections/` | Simgeler, Introduction, Methodology, Results, Conclusion, analitik çözümler (ek), kaynaklar |
| `figures/` | `scripts/figures.py` ve `scripts/figures3d.py`, `scripts/figures_exp.py` çıktısı (kontur: PNG 300 dpi, grafik: PDF) |
| `tables/` | `scripts/tables.py` çıktısı; sayılar `../validation/*/results.csv`'den gelir |
| `scripts/` | Şekil ve tablo betikleri |

Raporda ayar ve yakınsama ayrıntısı yoktur: modüller `../MODULES.md`, ayarlar `../cases/tutorial/tutorial.vars`.

Yeniden derleme: `python3 scripts/figures.py; python3 scripts/figures3d.py; python3 scripts/figures_exp.py; python3 scripts/tables.py; make`
