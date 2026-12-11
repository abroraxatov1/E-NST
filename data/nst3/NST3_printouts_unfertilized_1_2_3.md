# NST 3.0 — Uchta o‘g‘itlanmagan tajriba natijalarining to‘liq jamlanmasi

## Hujjat haqida

Ushbu Markdown hujjat uchta alohida PDF hisobotidagi ma’lumotlarni yagona tartibli hujjatga jamlaydi:

1. `Unfertilized 1 plu RH b=1.pdf`
2. `Unfertilized 2 plu RH b=0,5.pdf`
3. `Unfertilized 3 plu RH b=0,3.pdf`

Har bir PDF 4 sahifadan iborat. Jami 12 sahifa ko‘rib chiqildi. Hisobotlar NST 3.0 dasturida olingan bo‘lib, barchasida quyidagi sharoit ko‘rsatilgan:

**“Planal condition, K-HCl, with root hairs unfertilized”**  
Ya’ni hisobot sarlavhasidagi ifoda bo‘yicha: planal sharoit, K-HCl tizimi, ildiz tukchalari mavjud va o‘g‘itlanmagan.

PDF sahifalaridagi sonli yozuvlar, ilmiy belgilar va birliklar imkon qadar asl ko‘rinishida saqlandi. Vergul o‘nli ajratgich sifatida ishlatiladi; masalan, `1,98E-5` asl hisobotdagi `1.98E-5` yozuviga teng. `E-5` eksponensial yozuv bo‘lib, `× 10⁻⁵` ni anglatadi.

> **Transkripsiya haqida eslatma.** Manbalar skanerlangan sahifalardan iborat. Quyidagi jadvallar sahifalardagi bosma qiymatlardan ko‘chirildi. Qo‘lda yozilgan ayrim chekka qaydlar aniq o‘qilmagani sababli ular alohida qayd etildi va bosma natijalar bilan aralashtirilmadi. Grafiklarda alohida koordinata nuqtalari sonli jadval ko‘rinishida berilmagan; shu sababli grafiklarning o‘qlari, legendasi va ko‘rinadigan tendensiyalari tavsiflandi, ulardan yangi aniq sonlar taxmin qilinmadi.

---

# 1. Uchala tajriba uchun umumiy model parametrlari

Quyidagi parametrlar uchala PDFning 1-sahifasida bir xil qiymatlarda berilgan.

## 1.1. Transport parametrlari

| Belgi | Qiymat | Birlik |
|---|---:|---|
| `D_l` | `1,98E-5` | cm²/s |
| `θ` | `0,3` | — |
| `f` | `0,3` | — |
| `v₀` | `2,70E-7` | cm/s |

## 1.2. Ildiz parametrlari

| Belgi | Qiymat | Birlik |
|---|---:|---|
| `Imax` | `1,73E-5` | μmol/cm²/s |
| `Km` | `2,63E-2` | μmol/cm³ |
| `Cmin` | `1,10E-3` | μmol/cm³ |

## 1.3. Ildiz tukchalari parametrlari

| Belgi | Qiymat | Birlik |
|---|---:|---|
| `Imax` | `1,73E-5` | μmol/cm²/s |
| `Km` | `2,63E-2` | μmol/cm³ |
| `Cmin` | `1,10E-3` | μmol/cm³ |
| `r₀` | `5,00E-4` | cm |

Ildiz va ildiz tukchalari uchun `Imax`, `Km` hamda `Cmin` qiymatlari hisobotlarda bir xil ko‘rsatilgan.

## 1.4. Geometrik parametrlar

| Belgi | Qiymat | Birlik / izoh |
|---|---:|---|
| `r₀` | `73` | cm — hisobotda aynan shunday yozilgan |
| `r₁` | `74,8` | cm — hisobotda aynan shunday yozilgan |
| `n` | `80` | — |
| `L₀` | `1` | cm |
| `L₁` | `1,00E+0` | cm |
| `k` | `0` | d⁻¹, `(Lin.)` belgisi bilan |

**Muhim:** geometriya jadvalidagi `r₀ = 73 cm` va `r₁ = 74,8 cm` qiymatlari hamda natijalar jadvalidagi `73,000` dan boshlanuvchi radius qiymatlari manbada qanday berilgan bo‘lsa, shunday saqlandi. Ular birlik yoki o‘lcham jihatidan tahrir qilinmadi.

## 1.5. Ildiz tukchalari uchun `r₁` jadvali

Ushbu jadval uchala tajribaning 1-sahifasida bir xil.

| `r` (cm) | `0,025` | `0,05` | `0,075` | `0,1` | `0,125` |
|---|---:|---:|---:|---:|---:|
| `r₁` (cm) | `5,70E-3` | `7,00E-3` | `9,90E-3` | `1,40E-2` | `2,70E-2` |

## 1.6. 1-sahifadagi geometrik tasvir

Har bir PDFning 1-sahifasida parametrlar ostida aylana shaklidagi geometrik tasvir berilgan. Aylana ostida **`1 mm`** masshtab yozuvi mavjud. Uchala hisobotdagi ushbu tasvirlar bir xil ko‘rinishda.

---

# 2. Tajriba 1 — Unfertilized 1, `a = 1`, `b = 40,5`

## 2.1. Hisobot identifikatsiyasi

| Maydon | Ma’lumot |
|---|---|
| Fayl nomi | `Unfertilized 1 plu RH b=1.pdf` |
| Dastur | NST 3.0 |
| Sharoit | Planal condition, K-HCl, with root hairs unfertilized |
| Sorption varianti | Freundlich `a = 1`, `b = 40,5`, `c = 0` |
| Boshlang‘ich konsentratsiya | `Ci = 6,20E-1 μmol/cm³` |
| Hisobot vaqti | 21.11.2026, 13:41:20 |
| Sahifalar | 4 |

## 2.2. Sorption parametrlari

| Parametr | Qiymat | Birlik / izoh |
|---|---:|---|
| Freundlich-`b` | `40,5` | — |
| Freundlich-`a` | `1` | — |
| Freundlich-`c` | `0` | — |
| `Ci` | `6,20E-1` | μmol/cm³ |

Ushbu tajribaning keyingi natijalar bilan taqqoslashdagi asosiy farqlovchi sorption ko‘rsatkichlari `Freundlich-a = 1` va `Freundlich-b = 40,5` dir.

## 2.3. Vaqt bo‘yicha asosiy natijalar

PDFning 2-sahifasidagi **Results** jadvali. Ustunlar 0, 1, 4 va 7 kunlarni bildiradi.

| Ko‘rsatkich | 0 d | 1 d | 4 d | 7 d | Birlik |
|---|---:|---:|---:|---:|---|
| Influx | `1,66E-5` | `7,96E-6` | `1,56E-6` | `1,06E-6` | μmol/cm²/s |
| Inflow | `7,61E-3` | `3,65E-3` | `7,14E-4` | `4,87E-4` | μmol/cm/s |
| Uptake | `0,00E+0` | `3,15E+2` | `5,00E+2` | `6,27E+2` | μmol/cm |
| Infl.-Hairs | `1,47E-2` | `1,01E-2` | `2,88E-3` | `1,68E-3` | μmol/cm/s |
| Upt.-Hairs | `0,00E+0` | `8,72E+2` | `1,62E+3` | `2,05E+3` | μmol/cm |
| Infl.-Sum | `2,23E-2` | `1,37E-2` | `3,60E-3` | `2,17E-3` | μmol/cm/s |
| Upt.-Sum | `0,00E+0` | `1,19E+3` | `2,12E+3` | `2,68E+3` | μmol/cm |

**Jadvaldagi nomlarni saqlash:** `Influx`, `Inflow`, `Uptake`, `Infl.-Hairs`, `Upt.-Hairs`, `Infl.-Sum` va `Upt.-Sum` atamalari asl hisobotdagi yozilishida qoldirildi.

## 2.4. Radius bo‘yicha eritma konsentratsiyasi

PDFning 2-sahifasidagi **Radius — Concentration -->** jadvali. Konsentratsiya ustunlari 0, 1, 4 va 7 kun natijalarini bildiradi.

| Radius (hisobotdagi yozuv) | 0 d | 1 d | 4 d | 7 d |
|---:|---:|---:|---:|---:|
| `73,000` | `6,20E-1` | `4,99E-3` | `3,84E-3` | `3,28E-3` |
| `73,111` | `6,20E-1` | `3,30E-1` | `1,44E-1` | `1,09E-1` |
| `73,223` | `6,20E-1` | `5,91E-1` | `4,13E-1` | `3,26E-1` |
| `73,334` | `6,20E-1` | `6,19E-1` | `5,53E-1` | `4,81E-1` |
| `73,446` | `6,20E-1` | `6,20E-1` | `6,03E-1` | `5,64E-1` |
| `73,558` | `6,20E-1` | `6,20E-1` | `6,16E-1` | `6,00E-1` |
| `73,670` | `6,20E-1` | `6,20E-1` | `6,19E-1` | `6,14E-1` |
| `73,782` | `6,20E-1` | `6,20E-1` | `6,20E-1` | `6,18E-1` |
| `73,895` | `6,20E-1` | `6,20E-1` | `6,20E-1` | `6,20E-1` |
| `74,007` | `6,20E-1` | `6,20E-1` | `6,20E-1` | `6,20E-1` |
| `74,120` | `6,20E-1` | `6,20E-1` | `6,20E-1` | `6,20E-1` |
| `74,233` | `6,20E-1` | `6,20E-1` | `6,20E-1` | `6,20E-1` |
| `74,346` | `6,20E-1` | `6,20E-1` | `6,20E-1` | `6,19E-1` |
| `74,459` | `6,20E-1` | `6,20E-1` | `6,18E-1` | `6,18E-1` |
| `74,573` | `6,20E-1` | `6,20E-1` | `6,18E-1` | `6,16E-1` |
| `74,686` | `6,20E-1` | `6,19E-1` | `6,15E-1` | `6,11E-1` |

## 2.5. O‘sib borayotgan ildiz tizimi bo‘yicha uptake

PDFning 2-sahifasidagi **Uptake by growing root system** jadvali.

| Ko‘rsatkich | Root cyl. | Hairs | Sum | Birlik |
|---|---:|---:|---:|---|
| Uptake by initial roots (`L₀·U_T`) | `6,27E+2` | `2,05E+3` | `2,68E+3` | μmol |
| Uptake by new roots `Σ(ΔLᵢ·U_t)` | `1,48E-12` | `4,55E-12` | `6,03E-12` | μmol |
| Total uptake | `6,27E+2` | `2,05E+3` | `2,68E+3` | μmol |
| Average inflow | `1,04E-2` | `3,40E-3` | `4,43E-3` | μmol/cm/s |
| Average influx | `2,26E-6` | — | — | μmol/cm²/s |

`Average influx` qatorida hisobotda bitta qiymat berilgan; u `Root cyl.`, `Hairs` va `Sum` ustunlaridan alohida birlashtirilgan umumiy ko‘rsatkich sifatida ko‘rsatilgan.

## 2.6. Grafiklar va tasvirlar

### 2.6.1. 3-sahifa — Concentration in solution (`Cl/Cli`)

Grafik sarlavhasi:

**“Planal condition, K-HCl, with root hairs unfertilized — Concentration in solution (Cl/Cli)”**

- Gorizontal o‘q: `r (cm)`, taxminan 0 dan 2,0 cm gacha.
- Vertikal o‘q: `Cl/Cli`, 0,0 dan 1,0 gacha.
- Legendadagi vaqtlar: `0 d`, `1 d`, `4 d`, `7 d`.
- Grafikda ildiz yaqinida nisbiy konsentratsiya pasayishi, radius ortishi bilan esa qiymatning 1 ga yaqinlashishi ko‘rsatilgan.
- 0 kun egri chizig‘i boshlang‘ich holatni ifodalaydi; 1, 4 va 7 kun egri chiziqlari vaqt davomida hosil bo‘lgan konsentratsiya profilini ko‘rsatadi.

### 2.6.2. 3-sahifa — Inflow

- Gorizontal o‘q: `t (d)`, 0–8 kun oralig‘i.
- Vertikal o‘q: inflow, grafik shkalasi 0 dan 0,025 gacha.
- Legendadagi qatorlar: `Root`, `Hairs`, `Sum`.
- Uchala oqim ko‘rsatkichi ham vaqt o‘tishi bilan kamayadi.
- Grafikda `Sum` egri chizig‘i umumiy oqimni, `Root` ildiz silindri oqimini, `Hairs` esa ildiz tukchalari oqimini bildiradi.

### 2.6.3. 4-sahifa — Uptake

- Gorizontal o‘q: `t (d)`, 0–8 kun.
- Vertikal o‘q: `Uptake`; grafik shkalasi 0–3000 oralig‘ida.
- Legendadagi qatorlar: `Root`, `Hairs`, `Sum`.
- Ildiz, ildiz tukchalari va ularning yig‘indisi bo‘yicha uptake vaqt o‘tishi bilan ortib boradi.
- Umumiy uptake (`Sum`) grafikda eng yuqori egri chiziq sifatida ko‘rsatilgan.

### 2.6.4. 4-sahifa — Root Hairs (`Cl/Cli`)

- Grafik sarlavhasi: `Root Hairs (Cl/Cli)`.
- Gorizontal o‘q: `r (cm)`, 0–10 cm.
- Vertikal o‘q: 0,0–1,0.
- Sahifada grafik koordinata maydoni mavjud, lekin unda chizilgan ma’lumot egri chizig‘i ko‘rinmaydi.

## 2.7. Qo‘lda yozilgan qayd

2-sahifaning pastki qismida qo‘lda yozilgan hisoblash mavjud. U quyidagicha o‘qiladi:

`2,68E+3 / 455 = 5,89` (qo‘lyozma shaklida).

Bu qayd bosma jadvalning bir qismi emas, balki sahifaga qo‘shimcha yozilgan hisoblashdir.

---

# 3. Tajriba 2 — Unfertilized 2, `a = 0,5`, `b = 31,89`

## 3.1. Hisobot identifikatsiyasi

| Maydon | Ma’lumot |
|---|---|
| Fayl nomi | `Unfertilized 2 plu RH b=0,5.pdf` |
| Dastur | NST 3.0 |
| Sharoit | Planal condition, K-HCl, with root hairs unfertilized |
| Sorption varianti | Freundlich `a = 0,5`, `b = 31,89`, `c = 0` |
| Boshlang‘ich konsentratsiya | `Ci = 6,20E-1 μmol/cm³` |
| Hisobot vaqti | 21.11.2026, 13:48:30 |
| Sahifalar | 4 |

## 3.2. Sorption parametrlari

| Parametr | Qiymat | Birlik / izoh |
|---|---:|---|
| Freundlich-`b` | `31,89` | — |
| Freundlich-`a` | `0,5` | — |
| Freundlich-`c` | `0` | — |
| `Ci` | `6,20E-1` | μmol/cm³ |

Ushbu tajribada birinchi tajribaga nisbatan Freundlich-`a` va Freundlich-`b` qiymatlari o‘zgartirilgan. Transport, ildiz, ildiz tukchalari va geometriya parametrlarida esa 1-bo‘limda ko‘rsatilgan umumiy qiymatlar saqlangan.

## 3.3. Vaqt bo‘yicha asosiy natijalar

PDFning 2-sahifasidagi **Results** jadvali.

| Ko‘rsatkich | 0 d | 1 d | 4 d | 7 d | Birlik |
|---|---:|---:|---:|---:|---|
| Influx | `1,66E-5` | `5,97E-6` | `5,29E-7` | `3,05E-7` | μmol/cm²/s |
| Inflow | `7,61E-3` | `2,74E-3` | `2,42E-4` | `1,40E-4` | μmol/cm/s |
| Uptake | `0,00E+0` | `2,37E+2` | `2,99E+2` | `3,36E+2` | μmol/cm |
| Infl.-Hairs | `1,47E-2` | `9,55E-3` | `3,05E-3` | `1,65E-3` | μmol/cm/s |
| Upt.-Hairs | `0,00E+0` | `8,25E+2` | `1,62E+3` | `2,04E+3` | μmol/cm |
| Infl.-Sum | `2,23E-2` | `1,23E-2` | `3,29E-3` | `1,79E-3` | μmol/cm/s |
| Upt.-Sum | `0,00E+0` | `1,06E+3` | `1,91E+3` | `2,38E+3` | μmol/cm |

## 3.4. Radius bo‘yicha eritma konsentratsiyasi

PDFning 2-sahifasidagi **Radius — Concentration -->** jadvali.

| Radius (hisobotdagi yozuv) | 0 d | 1 d | 4 d | 7 d |
|---:|---:|---:|---:|---:|
| `73,000` | `6,20E-1` | `2,81E-3` | `1,51E-3` | `1,54E-3` |
| `73,111` | `6,20E-1` | `2,38E-1` | `8,94E-2` | `6,61E-2` |
| `73,223` | `6,20E-1` | `5,36E-1` | `3,27E-1` | `2,53E-1` |
| `73,334` | `6,20E-1` | `6,08E-1` | `4,79E-1` | `3,97E-1` |
| `73,446` | `6,20E-1` | `6,19E-1` | `5,60E-1` | `4,94E-1` |
| `73,558` | `6,20E-1` | `6,20E-1` | `5,97E-1` | `5,54E-1` |
| `73,670` | `6,20E-1` | `6,20E-1` | `6,12E-1` | `5,88E-1` |
| `73,782` | `6,20E-1` | `6,20E-1` | `6,18E-1` | `6,05E-1` |
| `73,895` | `6,20E-1` | `6,20E-1` | `6,19E-1` | `6,14E-1` |
| `74,007` | `6,20E-1` | `6,20E-1` | `6,20E-1` | `6,17E-1` |
| `74,120` | `6,20E-1` | `6,20E-1` | `6,20E-1` | `6,18E-1` |
| `74,233` | `6,20E-1` | `6,20E-1` | `6,18E-1` | `6,18E-1` |
| `74,346` | `6,20E-1` | `6,20E-1` | `6,17E-1` | `6,17E-1` |
| `74,459` | `6,20E-1` | `6,20E-1` | `6,18E-1` | `6,15E-1` |
| `74,573` | `6,20E-1` | `6,20E-1` | `6,15E-1` | `6,11E-1` |
| `74,686` | `6,20E-1` | `6,17E-1` | `6,10E-1` | `6,05E-1` |

## 3.5. O‘sib borayotgan ildiz tizimi bo‘yicha uptake

PDFning 2-sahifasidagi **Uptake by growing root system** jadvali.

| Ko‘rsatkich | Root cyl. | Hairs | Sum | Birlik |
|---|---:|---:|---:|---|
| Uptake by initial roots (`L₀·U_T`) | `3,36E+2` | `2,04E+3` | `2,38E+3` | μmol |
| Uptake by new roots `Σ(ΔLᵢ·U_t)` | `7,39E-13` | `4,09E-12` | `4,83E-12` | μmol |
| Total uptake | `3,36E+2` | `2,04E+3` | `2,38E+3` | μmol |
| Average inflow | `5,55E-3` | `3,38E-3` | `3,93E-3` | μmol/cm/s |
| Average influx | `1,21E-6` | — | — | μmol/cm²/s |

## 3.6. Grafiklar va tasvirlar

### 3.6.1. 3-sahifa — Concentration in solution (`Cl/Cli`)

- Gorizontal o‘q: `r (cm)`, 0–2,0 cm.
- Vertikal o‘q: `Cl/Cli`, 0,0–1,0.
- Legendadagi vaqtlar: `0 d`, `1 d`, `4 d`, `7 d`.
- Grafikda ildiz yaqinida konsentratsiya nisbati past, masofa ortishi bilan esa 1,0 ga yaqinlashadigan profil tasvirlangan.
- Vaqt bo‘yicha to‘rtta holat alohida belgilangan.

### 3.6.2. 3-sahifa — Inflow

- Gorizontal o‘q: `t (d)`, 0–8 kun.
- Vertikal o‘q: inflow, 0–0,025.
- Legendadagi qatorlar: `Root`, `Hairs`, `Sum`.
- Grafikda ildiz, ildiz tukchalari va umumiy inflow vaqt o‘tishi bilan kamayadi.
- 0-kundagi umumiy inflow taxminan 0,022 atrofida ko‘rsatilgan; keyingi kunlarda grafik chiziqlari pasayadi. Bu grafikdan o‘qilgan taxminiy ko‘rinish tavsifi bo‘lib, asosiy aniq qiymatlar 3.3-jadvalda berilgan.

### 3.6.3. 4-sahifa — Uptake

- Gorizontal o‘q: `t (d)`, 0–8 kun.
- Vertikal o‘q: `Uptake`, 0–2500.
- Legendadagi qatorlar: `Root`, `Hairs`, `Sum`.
- Uchala ko‘rsatkich ham boshlang‘ich nuqtadan keyin ortadi.
- `Sum` egri chizig‘i eng yuqori, `Hairs` undan keyingi, `Root` esa pastroq chiziq sifatida ko‘rsatilgan.

### 3.6.4. 4-sahifa — Root Hairs (`Cl/Cli`)

- Gorizontal o‘q: `r (cm)`, 0–10 cm.
- Vertikal o‘q: 0,0–1,0.
- Koordinata maydoni bor, biroq sahifada ma’lumot egri chizig‘i ko‘rinmaydi.

## 3.7. Qo‘lda yozilgan qayd

2-sahifaning pastki qismida qo‘lda yozilgan hisoblash taxminan quyidagicha o‘qiladi:

`2,38E+3 / 455 = 5,23`.

Bu yozuv bosma natija jadvalidan tashqari qo‘shimcha qo‘lyozma qayddir.

---

# 4. Tajriba 3 — Unfertilized 3, `a = 0,3`, `b = 28,98`

## 4.1. Hisobot identifikatsiyasi

| Maydon | Ma’lumot |
|---|---|
| Fayl nomi | `Unfertilized 3 plu RH b=0,3.pdf` |
| Dastur | NST 3.0 |
| Sharoit | Planal condition, K-HCl, with root hairs unfertilized |
| Sorption varianti | Freundlich `a = 0,3`, `b = 28,98`, `c = 0` |
| Boshlang‘ich konsentratsiya | `Ci = 6,20E-1 μmol/cm³` |
| Hisobot vaqti | 21.11.2026, 13:52:54 |
| Sahifalar | 4 |

## 4.2. Sorption parametrlari

| Parametr | Qiymat | Birlik / izoh |
|---|---:|---|
| Freundlich-`b` | `28,98` | — |
| Freundlich-`a` | `0,3` | — |
| Freundlich-`c` | `0` | — |
| `Ci` | `6,20E-1` | μmol/cm³ |

Transport, ildiz, ildiz tukchalari va geometriya parametrlari 1-bo‘limda berilgan umumiy qiymatlar bilan bir xil.

## 4.3. Vaqt bo‘yicha asosiy natijalar

PDFning 2-sahifasidagi **Results** jadvali.

| Ko‘rsatkich | 0 d | 1 d | 4 d | 7 d | Birlik |
|---|---:|---:|---:|---:|---|
| Influx | `1,66E-5` | `4,62E-6` | `5,45E-7` | `4,47E-7` | μmol/cm²/s |
| Inflow | `7,61E-3` | `2,12E-3` | `2,50E-4` | `2,05E-4` | μmol/cm/s |
| Uptake | `0,00E+0` | `1,83E+2` | `2,48E+2` | `3,01E+2` | μmol/cm |
| Infl.-Hairs | `1,47E-2` | `8,61E-3` | `2,21E-3` | `1,18E-3` | μmol/cm/s |
| Upt.-Hairs | `0,00E+0` | `7,44E+2` | `1,32E+3` | `1,62E+3` | μmol/cm |
| Infl.-Sum | `2,23E-2` | `1,07E-2` | `2,46E-3` | `1,39E-3` | μmol/cm/s |
| Upt.-Sum | `0,00E+0` | `9,27E+2` | `1,56E+3` | `1,92E+3` | μmol/cm |

## 4.4. Radius bo‘yicha eritma konsentratsiyasi

PDFning 2-sahifasidagi **Radius — Concentration -->** jadvali.

| Radius (hisobotdagi yozuv) | 0 d | 1 d | 4 d | 7 d |
|---:|---:|---:|---:|---:|
| `73,000` | `6,20E-1` | `2,21E-3` | `1,71E-3` | `1,79E-3` |
| `73,111` | `6,20E-1` | `1,78E-1` | `8,16E-2` | `6,64E-2` |
| `73,223` | `6,20E-1` | `4,72E-1` | `2,81E-1` | `2,21E-1` |
| `73,334` | `6,20E-1` | `5,84E-1` | `4,22E-1` | `3,46E-1` |
| `73,446` | `6,20E-1` | `6,13E-1` | `5,11E-1` | `4,39E-1` |
| `73,558` | `6,20E-1` | `6,19E-1` | `5,63E-1` | `5,05E-1` |
| `73,670` | `6,20E-1` | `6,20E-1` | `5,92E-1` | `5,49E-1` |
| `73,782` | `6,20E-1` | `6,20E-1` | `6,07E-1` | `5,78E-1` |
| `73,895` | `6,20E-1` | `6,20E-1` | `6,14E-1` | `5,95E-1` |
| `74,007` | `6,20E-1` | `6,20E-1` | `6,17E-1` | `6,05E-1` |
| `74,120` | `6,20E-1` | `6,20E-1` | `6,18E-1` | `6,11E-1` |
| `74,233` | `6,20E-1` | `6,20E-1` | `6,18E-1` | `6,12E-1` |
| `74,346` | `6,20E-1` | `6,20E-1` | `6,17E-1` | `6,12E-1` |
| `74,459` | `6,20E-1` | `6,20E-1` | `6,15E-1` | `6,09E-1` |
| `74,573` | `6,20E-1` | `6,19E-1` | `6,11E-1` | `6,05E-1` |
| `74,686` | `6,20E-1` | `6,15E-1` | `6,05E-1` | `5,98E-1` |

## 4.5. O‘sib borayotgan ildiz tizimi bo‘yicha uptake

PDFning 2-sahifasidagi **Uptake by growing root system** jadvali.

| Ko‘rsatkich | Root cyl. | Hairs | Sum | Birlik |
|---|---:|---:|---:|---|
| Uptake by initial roots (`L₀·U_T`) | `3,01E+2` | `1,62E+3` | `1,92E+3` | μmol |
| Uptake by new roots `Σ(ΔLᵢ·U_t)` | `7,96E-13` | `3,18E-12` | `3,98E-12` | μmol |
| Total uptake | `3,01E+2` | `1,62E+3` | `1,92E+3` | μmol |
| Average inflow | `4,98E-4` | `2,68E-3` | `3,18E-3` | μmol/cm/s |
| Average influx | `1,09E-6` | — | — | μmol/cm²/s |

**Eslatma:** `Average inflow` qiymatining `Root cyl.` ustunidagi yozuvi skanerlangan jadvalda `4,98E-4` ko‘rinishida o‘qiladi; u manbadagi yozuv bo‘yicha saqlandi.

## 4.6. Grafiklar va tasvirlar

### 4.6.1. 3-sahifa — Concentration in solution (`Cl/Cli`)

- Gorizontal o‘q: `r (cm)`, 0–2,0 cm.
- Vertikal o‘q: `Cl/Cli`, 0,0–1,0.
- Legendadagi vaqtlar: `0 d`, `1 d`, `4 d`, `7 d`.
- Ildiz yaqinida nisbiy konsentratsiya past qiymatga tushadi.
- Radius ortishi bilan konsentratsiya nisbati 1,0 ga yaqinlashadi.
- Grafikda to‘rtta vaqt holati alohida belgilar bilan ko‘rsatilgan.

### 4.6.2. 3-sahifa — Inflow

- Gorizontal o‘q: `t (d)`, 0–8 kun.
- Vertikal o‘q: inflow, 0–0,025.
- Legendadagi qatorlar: `Root`, `Hairs`, `Sum`.
- Uchala ko‘rsatkichda ham 0-kundan keyingi pasayish ko‘rinadi.
- Grafikdagi umumiy oqim chizig‘i (`Sum`) ildiz va ildiz tukchalari oqimining yig‘indisini ifodalaydi.

### 4.6.3. 4-sahifa — Uptake

- Gorizontal o‘q: `t (d)`, 0–8 kun.
- Vertikal o‘q: `Uptake`, 0–2000.
- Legendadagi qatorlar: `Root`, `Hairs`, `Sum`.
- `Sum` egri chizig‘i eng yuqori qiymatlarni ko‘rsatadi.
- `Hairs` ildiz tukchalari hissasini, `Root` ildiz silindri hissasini bildiradi.
- Vaqt o‘tishi bilan barcha uch uptake ko‘rsatkichi ortib boradi.

### 4.6.4. 4-sahifa — Root Hairs (`Cl/Cli`)

- Gorizontal o‘q: `r (cm)`, 0–10 cm.
- Vertikal o‘q: 0,0–1,0.
- Grafik maydoni berilgan, lekin unda chizilgan egri chiziq yoki o‘lchov nuqtalari ko‘rinmaydi.

## 4.7. Qo‘lda yozilgan qayd

2-sahifaning quyi qismida qo‘lda yozilgan bo‘lishi mumkin bo‘lgan hisoblash mavjud. Unda surat qismida `1,92E+3` va maxrajda `455` ga o‘xshash yozuv ko‘rinadi. Natija qismi aniq o‘qilmagani sababli qo‘lyozma natijasi tasdiqlanmagan.

---

# 5. Uchala tajriba parametrlarining taqqoslanishi

## 5.1. Tajribalar orasidagi o‘zgaruvchan parametrlar

Uchala hisobotda transport, ildiz, ildiz tukchalari va geometriya parametrlarining qiymatlari bir xil. Asosiy o‘zgarish sorption parametrlarida:

| Tajriba | Freundlich-`a` | Freundlich-`b` | Freundlich-`c` | `Ci` (μmol/cm³) |
|---|---:|---:|---:|---:|
| Unfertilized 1 | `1` | `40,5` | `0` | `6,20E-1` |
| Unfertilized 2 | `0,5` | `31,89` | `0` | `6,20E-1` |
| Unfertilized 3 | `0,3` | `28,98` | `0` | `6,20E-1` |

## 5.2. Asosiy natijalar: 1, 4 va 7 kun

Quyidagi jadval uchta hisobotning `Results` jadvallaridagi qiymatlarni yonma-yon ko‘rsatadi.

| Ko‘rsatkich | Tajriba | 1 d | 4 d | 7 d | Birlik |
|---|---|---:|---:|---:|---|
| Influx | 1 | `7,96E-6` | `1,56E-6` | `1,06E-6` | μmol/cm²/s |
| Influx | 2 | `5,97E-6` | `5,29E-7` | `3,05E-7` | μmol/cm²/s |
| Influx | 3 | `4,62E-6` | `5,45E-7` | `4,47E-7` | μmol/cm²/s |
| Inflow | 1 | `3,65E-3` | `7,14E-4` | `4,87E-4` | μmol/cm/s |
| Inflow | 2 | `2,74E-3` | `2,42E-4` | `1,40E-4` | μmol/cm/s |
| Inflow | 3 | `2,12E-3` | `2,50E-4` | `2,05E-4` | μmol/cm/s |
| Uptake | 1 | `3,15E+2` | `5,00E+2` | `6,27E+2` | μmol/cm |
| Uptake | 2 | `2,37E+2` | `2,99E+2` | `3,36E+2` | μmol/cm |
| Uptake | 3 | `1,83E+2` | `2,48E+2` | `3,01E+2` | μmol/cm |
| Infl.-Hairs | 1 | `1,01E-2` | `2,88E-3` | `1,68E-3` | μmol/cm/s |
| Infl.-Hairs | 2 | `9,55E-3` | `3,05E-3` | `1,65E-3` | μmol/cm/s |
| Infl.-Hairs | 3 | `8,61E-3` | `2,21E-3` | `1,18E-3` | μmol/cm/s |
| Upt.-Hairs | 1 | `8,72E+2` | `1,62E+3` | `2,05E+3` | μmol/cm |
| Upt.-Hairs | 2 | `8,25E+2` | `1,62E+3` | `2,04E+3` | μmol/cm |
| Upt.-Hairs | 3 | `7,44E+2` | `1,32E+3` | `1,62E+3` | μmol/cm |
| Infl.-Sum | 1 | `1,37E-2` | `3,60E-3` | `2,17E-3` | μmol/cm/s |
| Infl.-Sum | 2 | `1,23E-2` | `3,29E-3` | `1,79E-3` | μmol/cm/s |
| Infl.-Sum | 3 | `1,07E-2` | `2,46E-3` | `1,39E-3` | μmol/cm/s |
| Upt.-Sum | 1 | `1,19E+3` | `2,12E+3` | `2,68E+3` | μmol/cm |
| Upt.-Sum | 2 | `1,06E+3` | `1,91E+3` | `2,38E+3` | μmol/cm |
| Upt.-Sum | 3 | `9,27E+2` | `1,56E+3` | `1,92E+3` | μmol/cm |

## 5.3. O‘sib borayotgan ildiz tizimi bo‘yicha yakuniy uptake taqqoslanishi

Quyidagi qiymatlar `Uptake by growing root system` jadvalidagi **Total uptake** qatoridan olingan. Ularning birligi μmol bo‘lib, yuqoridagi `Results` jadvalidagi `μmol/cm` birligidagi qiymatlar bilan aralashtirilmasligi kerak.

| Tajriba | Root cylinder (μmol) | Root hairs (μmol) | Sum (μmol) |
|---|---:|---:|---:|
| Unfertilized 1 | `6,27E+2` | `2,05E+3` | `2,68E+3` |
| Unfertilized 2 | `3,36E+2` | `2,04E+3` | `2,38E+3` |
| Unfertilized 3 | `3,01E+2` | `1,62E+3` | `1,92E+3` |

## 5.4. O‘rtacha inflow va influx taqqoslanishi

| Tajriba | Average inflow — Root cyl. | Average inflow — Hairs | Average inflow — Sum | Average influx |
|---|---:|---:|---:|---:|
| Unfertilized 1 | `1,04E-2` | `3,40E-3` | `4,43E-3` | `2,26E-6` |
| Unfertilized 2 | `5,55E-3` | `3,38E-3` | `3,93E-3` | `1,21E-6` |
| Unfertilized 3 | `4,98E-4` | `2,68E-3` | `3,18E-3` | `1,09E-6` |

Birinchi uchta ustun uchun birlik `μmol/cm/s`, oxirgi ustun uchun birlik `μmol/cm²/s`.

## 5.5. 7-kundagi radius bo‘yicha konsentratsiya — yaqin ildiz nuqtasi

Radius jadvalidagi birinchi qator (`73,000`) 7-kun uchun:

| Tajriba | `C` qiymati (`73,000`, 7 d) |
|---|---:|
| Unfertilized 1 | `3,28E-3` |
| Unfertilized 2 | `1,54E-3` |
| Unfertilized 3 | `1,79E-3` |

Bu qiymatlar faqat hisobotning birinchi radius nuqtasidagi 7-kun konsentratsiyasidir. Ular butun radius bo‘yicha o‘rtacha konsentratsiya emas.

---

# 6. Grafiklar bo‘yicha umumiy izoh va o‘qish tartibi

Uchala PDFda grafiklarning tarkibi bir xil:

| PDF sahifasi | Grafik nomi | X o‘qi | Y o‘qi | Mazmuni |
|---|---|---|---|---|
| 3-sahifa, yuqori | Concentration in solution (`Cl/Cli`) | `r (cm)` | `Cl/Cli` | Eritmadagi nisbiy konsentratsiyaning radius bo‘yicha profili |
| 3-sahifa, pastki | Inflow | `t (d)` | Inflow | Ildiz, ildiz tukchalari va yig‘indi inflow qiymatlarining vaqt bo‘yicha o‘zgarishi |
| 4-sahifa, yuqori | Uptake | `t (d)` | Uptake | Ildiz, ildiz tukchalari va yig‘indi uptake qiymatlarining vaqt bo‘yicha o‘zgarishi |
| 4-sahifa, pastki | Root Hairs (`Cl/Cli`) | `r (cm)` | `Cl/Cli` | Ildiz tukchalari uchun konsentratsiya profili grafigi; koordinata maydoni bor, lekin egri chiziq ko‘rinmaydi |

## 6.1. Belgilar (legendalar)

Grafiklarda quyidagi belgilar ishlatilgan:

- `+` — `0 d` yoki ayrim grafiklarda `Root`.
- `×` — `1 d` yoki ayrim grafiklarda `Hairs`.
- `▽` — `4 d` yoki ayrim grafiklarda `Sum`.
- `△` — `7 d`.

Belgilarning ma’nosi grafik turiga bog‘liq; shu sababli ularni har bir grafikdagi legenda bilan birga o‘qish kerak.

## 6.2. Grafiklardan to‘g‘ridan-to‘g‘ri kuzatiladigan holatlar

1. `Cl/Cli` grafiklarida ildiz yaqinida nisbiy konsentratsiya pasaygan, ildizdan uzoqlashganda esa boshlang‘ich nisbiy darajaga yaqinlashgan.
2. `Inflow` grafiklarida vaqt o‘tishi bilan oqimning kamayishi tasvirlangan.
3. `Uptake` grafiklarida vaqt o‘tishi bilan yig‘ilgan uptake ortib boradi.
4. Uchala PDFning 4-sahifasidagi `Root Hairs (Cl/Cli)` koordinata maydonida ko‘rinadigan natija egri chizig‘i mavjud emas.

Bu kuzatishlar grafiklarning ko‘rinishiga asoslangan tavsifdir. Grafiklardan aniq koordinata qiymatlari olinmagan; aniq sonli tahlil uchun tegishli `Results` va radius jadvallaridagi raqamlar ishlatilishi kerak.

---

# 7. Manba sahifalari bo‘yicha to‘liq qamrov

| Tajriba | PDF sahifasi | Ushbu hujjatda keltirilgan ma’lumot |
|---|---:|---|
| Unfertilized 1 | 1 | NST 3.0, transport, sorption, root, root hair va geometry parametrlari; `r₁` jadvali; 1 mm aylana tasviri |
| Unfertilized 1 | 2 | Results jadvali; radius-konsentratsiya jadvali; growing root system uptake jadvali; qo‘lyozma qayd |
| Unfertilized 1 | 3 | `Cl/Cli` va `Inflow` grafiklari; qo‘lyozma chekka belgilari |
| Unfertilized 1 | 4 | `Uptake` va `Root Hairs (Cl/Cli)` grafiklari |
| Unfertilized 2 | 1 | NST 3.0, transport, sorption, root, root hair va geometry parametrlari; `r₁` jadvali; 1 mm aylana tasviri |
| Unfertilized 2 | 2 | Results jadvali; radius-konsentratsiya jadvali; growing root system uptake jadvali; qo‘lyozma qayd |
| Unfertilized 2 | 3 | `Cl/Cli` va `Inflow` grafiklari; qo‘lyozma chekka belgilari |
| Unfertilized 2 | 4 | `Uptake` va `Root Hairs (Cl/Cli)` grafiklari |
| Unfertilized 3 | 1 | NST 3.0, transport, sorption, root, root hair va geometry parametrlari; `r₁` jadvali; 1 mm aylana tasviri |
| Unfertilized 3 | 2 | Results jadvali; radius-konsentratsiya jadvali; growing root system uptake jadvali; qo‘lyozma qayd |
| Unfertilized 3 | 3 | `Cl/Cli` va `Inflow` grafiklari; qo‘lyozma chekka belgilari |
| Unfertilized 3 | 4 | `Uptake` va `Root Hairs (Cl/Cli)` grafiklari |

---

# 8. Ma’lumotlardan foydalanishda muhim eslatmalar

1. Uchala tajribada umumiy transport, ildiz, ildiz tukchalari va geometriya parametrlari bir xil ko‘rsatilgan.
2. Tajribalar o‘rtasidagi ko‘rsatilgan asosiy farq Freundlich sorption parametrlaridir: `a` va `b`. `c = 0` va `Ci = 6,20E-1 μmol/cm³` uchalasida bir xil.
3. `Results` jadvalidagi `Uptake` va `Upt.-Sum` birliklari `μmol/cm`; `Uptake by growing root system` jadvalidagi uptake birliklari esa `μmol`. Ularni bir xil kattalik sifatida to‘g‘ridan-to‘g‘ri solishtirmaslik kerak.
4. Radius-konsentratsiya jadvallaridagi radius yozuvlari manbadagidek saqlandi. Geometriya qismidagi `r₀ = 73 cm` va `r₁ = 74,8 cm` qiymatlari ham o‘zgartirilmadi.
5. Uchinchi tajribaning `Average inflow — Root cyl.` qiymati bosma jadvalda `4,98E-4` ko‘rinishida o‘qiladi va shu shaklda qoldirildi.
6. Grafiklarning aniq sonli koordinatalari alohida jadval tarzida berilmagan. Shu sababli grafikdan taxminiy nuqtalar yasalmadi.
7. Skanerdagi ayrim qo‘lyozma qaydlar noaniq. Ular bosma model natijalari sifatida ishlatilmasligi kerak.

---

## Yakun

Ushbu hujjatda uchta NST 3.0 PDF hisobotining 12 sahifasida ko‘rsatilgan asosiy bosma ma’lumotlar: model parametrlari, sorption parametrlarining farqlari, 0/1/4/7 kunlik natijalar, radius bo‘yicha konsentratsiya jadvallari, growing root system uptake jadvallari, grafiklarning o‘qlari va legendalari hamda ko‘rinadigan qo‘lyozma qaydlar birlashtirildi.

**Asl manbalar:**  
- `Unfertilized 1 plu RH b=1.pdf` — 4 sahifa.  
- `Unfertilized 2 plu RH b=0,5.pdf` — 4 sahifa.  
- `Unfertilized 3 plu RH b=0,3.pdf` — 4 sahifa.
