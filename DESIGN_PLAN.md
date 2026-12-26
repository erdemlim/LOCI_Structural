# FVM_structural — Tasarım ve Yol Haritası

> Modül listesi: `MODULES.md`. Ayarlar: `cases/tutorial/tutorial.vars`. Denklemler: `report/main.pdf`.

LOCI/FVM üzerinde, **Demirdžić & Muzaferija (1994)** "Finite Volume Method for
Stress Analysis in Complex Domains" (IJNME 37:3751–3766) makalesindeki *segregated,
deferred-correction* yöntemiyle, küçük-şekil-değiştirmeli izotropik lineer
elastisite (statik denge) çözücüsü.

Referans Python uygulaması: `../fvm_elasticity_2d` (yapısal Cartesian, plane-strain,
2D). Referans LOCI iskeleti: `../SIMPLE` (pressure-based SIMPLE çözücü).

Hedef (bu turda kararlaştırıldı): **baştan genel unstructured / 3D**. "2D" vakalar
tek hücre kalınlığında slab + z-yüzlerinde symmetry ile (plane-strain) elde edilir.

---

## 1. Temel fikir: yapısal çözücü SIMPLE'dan DAHA basittir

SIMPLE'da işin zorluğu basınç-hız bağlaşımıydı (Rhie-Chow, basınç düzeltme,
süreklilik). Elastisitede **basınç yok, süreklilik yok, konveksiyon yok.** Geriye
eksplisit terimlerle bağlaşan **üç difüzyon-benzeri denklem** kalıyor.

Denklem (5), izotermal hâl (termal terim atılmış):

```
∮_S [ μ(∇w + ∇wᵀ) + λ(∇·w) I ] · n dS  +  ∫_V f dV  =  0
```

Kontrol hacmi başına, yüzler `j` üzerinden toplam (denklem 9):

```
Σ_f [ μ ∇w·n  +  μ (∇w)ᵀ·n  +  λ (∇·w) n ] S_f  +  f V  =  0
```

`w = (u, v, w)` yer değiştirme vektörü, `μ, λ` Lamé sabitleri.

### Implicit / explicit ayrımı (deferred correction — makale §3.2, adım 1–4)

Makale yöntemi: katsayı matrislerinin (C_j) **sadece köşegen kısmını implicit**
tutar, geri kalan her şeyi eksplisit kaynak vektörü `c`'ye atar (denklem 12–13).
Bu, senin `momentum.loci`'deki desenin birebir aynısı:

| Terim | Ele alış | LOCI karşılığı |
|---|---|---|
| `μ ∇w_k·n` ortogonal kısmı | **Implicit** köşegen Laplacian `μ S_f/d (w_F − w_C)` | `fluxCfVisc = μ·EfMag/distanceMag` |
| `μ ∇w_k·n` non-ortogonal düzeltme | Eksplisit, yüz gradyanı | `fluxVf = μ·dot(grads_f(w_k), Tf)` |
| `μ (∇w)ᵀ·S_f` (transpoz/shear) | Eksplisit | `shear2ndPart` (momentum.loci'deki gibi) |
| `λ (∇·w) S_f` (dilatasyon) | **Eksplisit — YENİ terim** | `dilatation` (aşağıda) |
| `f V` (body force) | Eksplisit kaynak | `bodyForce·vol` |

**SIMPLE'a göre farklar:**
- ÇIKAR: `mdotf` (konveksiyon) — her yerde sıfır, tüm `std::max($mdotf,...)` terimleri
  ve `rhiechow.loci`, `pce.loci`, `correction.loci`'nin mdot kısmı düşer.
- ÇIKAR: `rhsMomP = vol·grads(p)` (basınç gradyanı kaynağı) — basınç yok.
- EKLE: `λ (∇·w) S_f` dilatasyon terimi (elastisiteye özgü inter-component bağlaşım).
- `μ` artık viskozite değil, Lamé kayma modülü; ama difüzyon katsayısı olarak rolü aynı.

Her bileşenin matrisi yalnız Laplacian komşu bağlaşımını içerir → **simetrik,
köşegen-baskın, SIMPLE'daki uInt/vInt/wInt ile aynı yapı.** Bileşenler arası bağlaşım
(`λ div` ve `μ ∇ᵀ`) tamamen eksplisit `b`'dedir. Yani mevcut lineer çözücüler
(FSGS/LSGS/SGS/petsc) hiç değişmeden çalışır.

---

## 2. Algoritma akışı (bir `{n}` dış iterasyonu)

```
displacement.loci   →   solve uStar, vStar, wStar  (her biri implicit Laplacian + eksplisit kaynak)
        ↓
update.loci         →   w{n+1} = uRelax·wStar{n} + (1−uRelax)·w{n}   (under-relaxation)
        ↓
convergenceCheck    →   normalize edilmiş rezidüeller + collapse
```

İç iterasyon yok (SIMPLE'daki gibi). Her `{n}`'de u→v→w sırayla çözülür; eksplisit
kaynaklar en güncel `w{n}`'den hesaplanır (Gauss-Seidel tarzı segregated sweep,
Python `solver.py`'deki dış döngüyle aynı mantık).

> **Hızlandırma (2026-12):** lineer sistemler düzeltme formunda çözülür (`δw`, RHS =
> rezidüel; `ksp_rtol` ~1e-2 yeter) ve dış döngü Anderson ile hızlandırılır
> (`update.loci`, `sldAndersonDepth`). Durum vektörü `(w, sldDispJump)`'tır: `{n}`'de
> geciktirilen yeni bir alan eklenirse o da aynı katsayılarla karıştırılmalıdır.

> Not (Python ile fark): Python her dış iterasyonda u çözüp **relax edip sonra** v'yi
> güncel u'dan kuruyor (`solver.py`). LOCI `{n}` modelinde üç bileşen aynı `{n}`'de
> `w{n}`'den beslenir; bu Jacobi-tarzıdır ve yakınsama biraz farklı olur ama aynı
> sabit noktaya gider. İstersek u→v→w'yi ayrı `{n}` alt-adımlarına bölerek tam
> Gauss-Seidel yapabiliriz; ilk sürümde basit tutalım.

---

## 2.5. Appendix term-by-term ayrıklaştırma (makale denk. 16–23) — OTORİTE

Python *değil*, makalenin Appendix'i ayrıklaştırmanın doğruluk otoritesidir. 2D
Cartesian türetme (genel unstructured'a taşıyacağımız mantık):

x-yönü denge (denk. 16), yüz tractionları (denk. 17–18):
```
σxx = 2μ ∂u/∂x + λ(∇·w)          (doğu/batı yüz, normal x'te)
σyx = μ(∂u/∂y + ∂v/∂x)           (kuzey/güney yüz, normal y'de)
```

Ayrıklaştırılmış denklem (denk. 22, denk. 12'nin karşılığı):
```
(C_E+C_W+C_N+C_S) u_P − C_E u_E − C_W u_W − C_N u_N − C_S u_S = c
```
katsayılar (denk. 21):
```
C_E = C_W = (2μ+λ)·S/δx     ← eksen-HİZALI yüz (u-denklemi için d/b)
C_N = C_S = μ·S/δy          ← DİK yüz (k/g)
c = λ(S_e/δy_e)(v_ne−v_se) − λ(S_w/δy_w)(v_nw−v_sw)
  + μ(S_n/δy_n)(v_ne−v_nw) − μ(S_s/δy_s)(v_se−v_sw) + f_xP·V
```
`v_ne, v_nw, v_se, v_sw` = dört komşunun **bilineer interpolasyonu** (next-nearest
neighbour). Bu, Python'un `compute_corner_field`'ı = LOCI `gradv3d_f` ile değişir.

### ★ Plandaki düzeltme: implicit katsayı izotropik μ DEĞİL

§4a'da implicit köşegeni `μ·S/d` yazmıştım — yanlış. Appendix gösteriyor: implicit
katsayı yüz normali bileşen yönüyle hizalıyken `(2μ+λ)`, dikken `μ`. Genel
unstructured türetme (u-denklemi tractionunun u-terimlerini gruplayınca):
```
t_x'in u-terimleri = μ(∇u·n)  +  (μ+λ)(∂u/∂x)·n_x
                     └izotropik Laplacian┘  └normal sertlik fazlası┘
```
→ her bileşen k için temiz yüz implicit katsayısı:
```
a_f = [ μ + (μ+λ)·n_k² ] · S/d        (hizalı→(2μ+λ)S/d, dik→μS/d)
```

**Önemli:** bu doğruluk değil **yakınsama** meselesidir. Deferred-correction olduğu
için eksplisit `c` her dış iterasyonda güncellenir; yakınsamada split fark etmez.
Strateji:
- **Milestone 2:** basit izotropik `μ` Laplacian implicit + kalan her şey eksplisit
  (kolay, doğru, biraz yavaş; daha çok under-relaxation gerekebilir).
- **Milestone 3+:** `[μ+(μ+λ)n_k²]S/d` normal düzeltmesi (Appendix C_E/C_N'i kurtarır,
  daha iyi köşegen baskınlık, hızlı yakınsar).

### Sınır koşulu (denk. 23, Fig. 14) — tahmin DOĞRULANDI

Sınırda olan yüz için:
- **Traction verilirse:** `T_xe → t_Bx·S_e` (sadece RHS'e kuvvet; o yüzden implicit
  matris katkısı YOK).
- **Yer değiştirme verilirse:** `u_E → u_B` ifadesinde (face-difference içinde),
  `δxe` = hücre-merkezden sınıra mesafe → half-cell Dirichlet köşegen katkısı.

Termal terim (atıyoruz) Gauss teoremiyle body-force'a lumped — sonradan eklenirse
body-force-benzeri kaynak olur.

---

## 3. Dosya yapısı (SIMPLE'ı aynalar)

```
FVM_structural/
  Makefile              # SIMPLE'dan klon; OBJS listesi değişir
  main.loci             # ~birebir klon; query "solution"
  case.lh               # lid.lh analoğu; tip bildirimleri (Displacement, μ, λ, ...)
  varFileInputs.loci    # .vars okuma + default'lar (mu, lambda yerine E, nu)
  geom.loci             # ~birebir klon (Ef, Tf, distanceMag, EfMag, boundaryNormalDistanceMag)
  initialValues.loci    # w{n=0} = 0 (veya verilen başlangıç)
  displacement.loci     # ★ ÇEKİRDEK — momentum.loci analoğu (λ div EKLİ, konveksiyon/basınç YOK)
  update.loci           # correction.loci analoğu (sadece under-relax güncelleme, mdot yok)
  convergenceCheck.loci # rezidüeller + collapse koşulları
  stress.loci           # ★ post-process: σ = 2μD + λ(∇·w)I, von Mises (postprocess.py analoğu)
  plot.loci             # HDF5/extract çıktısı (Displacement, σ alanları)
  linearSolverFSGS.loci # ★ birebir klon
  linearSolverLSGS.loci # ★ birebir klon
  linearSolverSGS.loci  # ★ birebir klon
  # BC'ler:
  fixedDisp.loci        # Dirichlet: w = w_B  (wallBC.loci pattern)
  traction.loci         # Neumann: t = t_B  (pOutlet.loci pattern, kuvveti b'ye ekler)
  symmetryBC.loci       # w_n = 0, ∂w_t/∂n = 0  (symmetryBC.loci pattern; plane-strain için z-yüzleri)
  # vaka dosyaları:
  cantilever.vog / .vars / .lh   (ve diğer doğrulama vakaları)
```

★ = doğrudan klonlanabilir veya çok az değişir.

---

## 4. Çekirdek: `displacement.loci` taslağı

`case.lh` içinde yeni tipler:

```cpp
$type Displacement      store<vect3d> ;   // w = (u,v,w)
$type DisplacementStar  store<vect3d> ;
$type uDisp, vDisp, wDisp store<real> ;
$type mu     param<real> ;                // Lamé μ  (= E/(2(1+ν)))
$type lambda param<real> ;                // Lamé λ  (plane-strain: Eν/((1+ν)(1−2ν)))
$type E, nu  param<real> ;                // .vars'tan okunur; mu,lambda türetilir
$type bodyForce store<vect3d> ;           // f (birim hacim başına kuvvet)
$type uRelax param<real> ;
```

### 4a. Implicit köşegen (Laplacian) — `momentum.loci` deseni, transient YOK

> ★ DİKKAT: aşağıdaki taslak basit (Milestone 2) izotropik `μ` sürümüdür. Appendix
> doğru implicit katsayının `[μ+(μ+λ)n_k²]S/d` olduğunu gösteriyor (bkz. §2.5
> düzeltmesi). Milestone 3+'ta `fluxCfVisc` bileşene göre anizotropik yapılacak.

```cpp
// Milestone 2 (basit, izotropik): μ S_f / d  (over-relaxed orthogonal, Ef ile)
// Milestone 3+ (Appendix-doğru): vect3d(c + (mu+lambda)*n_x^2*S/d, c + ..n_y^2.., c + ..n_z^2..)
$rule pointwise(fluxCfVisc<-EfMag, distanceMag, mu), constraint((cl,cr)->geom_cells) {
  const real c = $mu*$EfMag/$distanceMag ;
  $fluxCfVisc = vect3d(c,c,c) ;
}

// Köşegen a_C reduction — #1 PARALEL KURAL: unit = identity (0).
// Burada transient (rho*V/dt) YOK, dolayısıyla unit'e konacak per-cell baseline de yok.
// Yine de deseni koru: reduction sadece yüz fluxlarını toplar.
$rule unit(sumFluxCf), constraint(geom_cells) { $sumFluxCf = vect3d(0,0,0) ; }
$rule apply(cl->sumFluxCf<-fluxCfVisc)[Loci::Summation], constraint(cl->geom_cells) {
  join($cl->$sumFluxCf, $fluxCfVisc) ; }
$rule apply(cr->sumFluxCf<-fluxCfVisc)[Loci::Summation], constraint(cr->geom_cells) {
  join($cr->$sumFluxCf, $fluxCfVisc) ; }

// Off-diagonal: u_F'nin katsayısı = −μ S_f/d
$rule pointwise(fluxFf<-EfMag, distanceMag, mu), constraint((cl,cr)->geom_cells) {
  $fluxFf = -$mu*$EfMag/$distanceMag ;
}
```

> ⚠️ Eğer kararlılık için sözde-transient / diyagonal güçlendirme (pseudo-time veya
> `α·V` köşegen ekleme) eklersek, bu per-cell baseline **kesinlikle** post-reduction
> bir pointwise kuralında eklenmeli, `unit`'te değil (CLAUDE.md #1 kural, seam hatası).
> Under-relaxation (`sumFluxCfUR = sumFluxCf/uRelax`) bunu zaten güvenli biçimde sağlar.

### 4b. Eksplisit kaynak `b` — üç parça

```cpp
// (i) non-ortogonal düzeltme:  μ ∇w_k_f · Tf   (momentum.loci fluxVf ile aynı)
$rule pointwise(fluxVf<-gradv3d_f(Displacement), Tf, mu), constraint((cl,cr)->geom_cells) {
  $fluxVf = $mu*dot($gradv3d_f(Displacement), $Tf) ;
}
// → sumFluxVf reduction (cl: +, cr: −) — momentum.loci ile birebir.

// (ii) transpoz/shear:  μ (∇w)ᵀ · S_f   (momentum.loci shear2ndPart ile birebir)

// (iii) dilatasyon (YENİ):  λ (∇·w)_f S_f
//   div w = trace(grad w) = ∂u/∂x + ∂v/∂y + ∂w/∂z  (yüz gradyanından)
$rule pointwise(dilatation<-gradv3d_f(Displacement), area, lambda), constraint((cl,cr)->geom_cells) {
  const vect3d Sf = $area.sada*$area.n ;
  const real divW = $gradv3d_f(Displacement).x.x
                  + $gradv3d_f(Displacement).y.y
                  + $gradv3d_f(Displacement).z.z ;
  $dilatation = $lambda*divW*Sf ;
}
// → sumDilatation reduction (cl: +, cr: −).

// b = sumFluxVf + sumShear2ndPart + sumDilatation + bodyForce·vol
//   (DİKKAT: SIMPLE'daki −rhsMomP ve transient terimleri YOK)
$rule pointwise(b<-sumFluxVf, sumShear2ndPart, sumDilatation, bodyForce, vol) {
  $b = $sumFluxVf + $sumShear2ndPart + $sumDilatation + $bodyForce*$vol ;
}
```

> `gradv3d_f(X).x` = X'in u-bileşeninin gradyan vektörü; `.x.x = ∂u/∂x` vb. Bu
> indeksleme `momentum.loci`'nin `shear2ndPart` kuralında zaten kullanılıyor; aynı
> konvansiyonu koru.

### 4c. Under-relaxation + lineer sistem — `momentum.loci` ile birebir

`sumFluxCfUR`, `bUR`, sonra `uInt_{B,D,L,U}`/`vInt_*`/`wInt_*` üçlüsü ve
`FSGSScalarSolve(uInt)` → `uStar` deseni **hiç değişmeden** kopyalanır.

---

## 5. Sınır koşulları

Python (`boundary.py`) → makale (§2.2) → LOCI eşlemesi:

| BC | Fizik | LOCI ele alış (referans dosya) |
|---|---|---|
| `fixed` (Dirichlet) | `w = w_B` | half-cell Dirichlet katsayısı diyagonale + `w_B` kaynağa. `wallBC.loci`'deki `boundaryNormalDistanceMag` + `fluxCfVisc`/`fluxVf` deseni |
| `traction` (Neumann) | `t = t_B` | kuvveti doğrudan `b`'ye ekle: `b += t_B · S_f`. `pOutlet.loci` deseni (matris katkısı yok). Sınır değeri `w_f`, `t_B`'den çözülen `∂w/∂n` ile kurulur; `w_f = w_C` sınır hücresi gradyanını bozar |
| `sldPressure(sldPWall=p)` | `t = −p n` (p>0 iter) | `traction.loci`; yüz normali ile kurulan traction |
| `sldMixed(sldFixU=..,sldFixV=..,sldFixW=..,sldTWall=[..])` | verilen bileşenlerde `w_k = w_B,k`, diğerlerinde `t_k = t_B,k` (varsayılan 0) | `traction.loci`; sabit bileşen implicit, tepki kuvveti RHS'te. Bilinmeyen seçenek adı koşuyu durdurur |
| Konuma bağlı değerler | bütün BC değerleri ve `sldBodyForceField: <fx=..,fy=..,fz=..>` tırnak içinde x, y, z formülü olabilir | `include/sldField.h`; BC yüz merkezinde, gövde kuvveti hücre merkezinde hesaplanır |
| Termal gerilme | `sigma = ... - (3 lambda + 2 mu) alpha (T-T0) I`; sıcaklık formülle verilir, ısı iletimi çözülmez | `varFileInputs.loci` (`sldThermC/F`), yüz kuvveti `sldDilatation` içinde; sınır kapanışı elastik traction `t + sldThermF n` ile çalışır |
| Köşe tetrahedronu | tek iç komşulu hücrede sınır kapanışı komşunun gradyanını kullanır | `gradient.loci` (`sldGradC`); aksi halde traction ile ıraksıyor |
| `symmetry` | `w_n=0, ∂w_t/∂n=0` | `symmetryBC.loci`. `w_f = (I−nn)(w_C + G_t·d)`; `G_t·d` atılırsa bozulmuş ağda hata inceltmeyle azalmaz. **Plane-strain için z-yüzlerine uygulanır** |
| `zero_gradient` | `∂w/∂n=0` | eksik komşu katkısı eklenmez |

`fixedDisp` ve `traction` katsayıları için `wallBC.loci`'deki tensor-projeksiyon
(`visc_flux1`, `area.n` ile) matematiği elastisitede de geçerli — μ difüzyonu aynı.
Traction BC'de ayrıca `λ(∇·w)` ve transpoz terimlerin sınır yüzü katkısı `b`'ye
eklenmeli (makale Appendix denklem 21).

---

> **Ortak kapanış (2026-12-26):** bütün sınır koşulları `include/sldBoundary.h` içindeki `sldFaceClosure`'dan geçer
> (`w_f − w_C = G_t·d + d_n q`, `t = μq + (λ+μ)(q·n)n + c`). Yüz gradyanı Loci'nin `gradv3d_f`'i değil, `gradient.loci`'deki
> `sldGradF`'tir: `gradv3d_f` ortogonal olmayan yüzde `G_t·d`'yi çıkarmaz. Sınır gerilmesi, yüze taşınmış teğetsel gradyandan
> hesaplanır (`sldBndExtrap: 1`; kaba üçgen ağda 0 daha az gürültülü). Türetim ve doğrulama: `report/main.pdf`.

## 6. Stress post-process — `stress.loci`

Çözüm sonrası, `grads(Displacement)` (hücre gradyanı) ile (Python `postprocess.py`,
makale denklem 4):

```
ε = ½(∇w + ∇wᵀ)
σ = 2μ ε + λ tr(ε) I
σ_zz = λ(ε_xx+ε_yy)         (plane-strain: ε_zz=0)
σ_vm = √(½[(σxx−σyy)²+(σyy−σzz)²+(σzz−σxx)²] + 3σxy²)
```

`extract -vtk` Volume.vtu en fazla geometri + **5 skaler** alır (CLAUDE.md notu);
σxx, σyy, σxy, σvm, |w| gibi ≤5 alan iste.

---

## 7. Paralel doğruluk (CLAUDE.md #1 kural burada da geçerli)

- Tüm `$rule unit(...)` köşegen/kaynak reduction'larında `unit` gövdesi = identity (0).
- Per-cell terim (body force, olası pseudo-transient) **post-reduction pointwise**'ta.
- Apply constraint'leri simetrik interior-face formunda: `(cl,cr)->geom_cells`.
- **En iyi regresyon koruması:** aynı vakayı serial ve parallel (np=2,4) küçük mesh'te
  çalıştırıp yakınsamış alanları diff'le. Partition çizgisinde fark = paralel hata.

---

## 8. Doğrulama planı

Python tarafı zaten analitik referans CSV'leri üretmiş (`fvm_elasticity_2d/*.csv`) —
LOCI çıktısını doğrudan bunlarla karşılaştırabiliriz:

1. **Patch test / constant displacement** — lineer alan tam reprodüksiyon (makine
   hassasiyeti). `patch_test.py` karşılığı.
2. **Uniaxial bar (sabit gerilme)** — `uniaxial_traction_bar.py`; σxx sabit, analitik.
3. **Cantilever beam** — `cantilever_beam.py` + `cantilever_centerline_*.csv` ile
   merkez hattı çökme karşılaştırması (mesh bağımlılığı dahil).
4. **Pure bending** — `pure_bending_verification.py` + `pure_bending_centerline_v_*.csv`;
   σxx lineer profili analitik çözümle.
5. **Manufactured solution** — `manufactured_solution.py`; body force ile zorlanmış,
   ikinci mertebe yakınsama (mesh küçüldükçe hata ~h²).
6. **Hole-in-plate (Kirsch)** — makale §4 test vakası: delikli plaka, stress
   konsantrasyonu, `r=1.25a`'da kayma gerilmesi profili. **Unstructured/karışık
   topolojiyi** (3-4-5 yüzlü hücreler, yerel rafine) test eden asıl benchmark —
   Python'un yapamadığı; analitik Kirsch çözümüyle kıyas.
7. **Serial-vs-parallel diff** — her vakada regresyon koruması (§7).

Mesh'ler **ayrı bir `benchmarks/` klasöründe** (kullanıcı `.vog`'ları kendi üretecek).
Her vaka: `.vog` mesh + `.vars` (E, ν, BC'ler) + extract → Python CSV / analitik kıyas.
2D vakalar tek-katman slab + z-yüzleri symmetry (plane-strain).

---

## 9. Yol haritası (milestone'lar)

| # | Milestone | Çıktı / kabul kriteri |
|---|---|---|
| 0 | **Bu doküman** | Mimari + eşleme onaylandı |
| 1 | İskelet | SIMPLE'dan klonla: `main`, `geom`, `case.lh`, `varFileInputs`, linear solver'lar, Makefile derlenir |
| 2 | **Tek-bileşen Laplacian** dikey dilimi | Sadece u, μ difüzyon + fixed/traction BC; küçük mesh'te çözülür, patch test geçer |
| 3 | İki/üç bileşen + eksplisit bağlaşım | `λ div` + `μ ∇ᵀ` eklenir; uniaxial bar analitikle uyumlu |
| 4 | Sınır koşulları tam | fixed/traction/symmetry; plane-strain z-symmetry doğrulanır |
| 5 | Stress post-process + plot | σ alanları, von Mises; cantilever & pure bending CSV kıyası |
| 6 | Paralel regresyon | serial-vs-parallel diff temiz; mesh bağımlılık (h²) çalışması |

---

## 10. Açık kararlar / riskler

- **Gauss-Seidel vs Jacobi segregated sweep** (§2 notu): ilk sürüm Jacobi-tarzı basit;
  gerekirse u→v→w'yi `{n}` alt-adımlarına böleriz.
- **Plane-strain ↔ 3D**: z-symmetry ile plane-strain elde edilir; tam 3D vakalar için
  symmetry yerine gerçek 3D BC'ler. Lamé λ formülü plane-strain'e göre (`varFileInputs`'ta).
- **Singüler sistem riski**: tamamen traction (Neumann) ile sınırlı bir cisim rigid-body
  moduna sahiptir (SIMPLE'daki enclosed-cavity null-space'i gibi). En az bir noktada
  Dirichlet pin veya bir vakada fixed kenar gerekir; aksi halde petsc dikkat ister
  (CLAUDE.md notu).
- **Traction BC'de tam katkı**: sadece `t_B·S_f` değil, sınır yüzünün `λ div` ve transpoz
  paylarının da tutarlı eklenmesi (makale Appendix denk. 21) — milestone 4'te dikkat.
- **Mesh üretimi**: tek-katman slab `.vog`'ları nasıl üreteceğiz? (SIMPLE'da hazır
  `lid*.vog` var; cantilever için yeni mesh gerekiyor — `meshes/` klasörü mevcut.)
```
