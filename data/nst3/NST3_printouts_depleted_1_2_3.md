# Uchta “Depleted” tajribasining batafsil tahlili

## 1. Hujjatning maqsadi va manbalar

Ushbu hujjat quyidagi uchta PDF-hisobotdagi ma’lumotlarni bir joyga jamlaydi, ularning parametrlarini, vaqt bo‘yicha natijalarini, radial konsentratsiya profillarini va grafiklarini tahlil qiladi hamda tajribalarni o‘zaro taqqoslaydi:

1. **Depleted 1 with root hairs.pdf** — 4 sahifa, hisobot vaqti: 06.11.2026, 17:03:48.
2. **Depleted 2 with root hairs a=0,5.pdf** — 4 sahifa, hisobot vaqti: 17.11.2026, 09:53:04.
3. **Depleted 3 with root hairs.pdf** — 4 sahifa, hisobot vaqti: 17.11.2026, 10:01:50.

Uchala hisobotda ham **NST 3.0** modeli, **“Planal condition, K-HCl, with root hairs”** sharti va “Depleted” deb belgilangan holat berilgan. Har bir PDFning 1-sahifasida boshlang‘ich parametrlar, 2-sahifasida sonli natijalar va jadvallar, 3–4-sahifalarida esa konsentratsiya, oqim va yutilish grafiklari keltirilgan.

> **Ma’lumotlarni talqin qilish bo‘yicha eslatma.** Quyidagi raqamlar PDF-jadvallaridan ko‘chirildi. Grafiklardan olingan qiymatlar esa aniq jadval ko‘rinishida berilmagan joylarda taxminiy va sifat jihatidan tavsiflanadi. Hisobotlarda ayrim parametrlarning fizik ma’nosi alohida izohlanmagan; shu sababli ularning nomlari va birliklari asl hisobotdagidek saqlandi.

---

## 2. Model va parametrlar

### 2.1. Uchala tajriba uchun umumiy shartlar

Uchala hisobotda quyidagi transport, ildiz va ildiz tukchalari parametrlari bir xil:

| Parametr | Hisobotdagi belgi | Qiymat | Birlik |
|---|---:|---:|---|
| Transport parametri | `D_L` | 1.98E-5 | cm²/s |
| Transport parametri | `θ` | 0.3 | — |
| Transport parametri | `f` | 0.3 | — |
| Transport parametri | `v₀` | 2.70E-7 | cm/s |
| Ildiz parametri | `Imax` | 1.73E-5 | μmol/cm²/s |
| Ildiz parametri | `Km` | 2.63E-2 | μmol/cm³ |
| Ildiz parametri | `Cmin` | 1.10E-3 | μmol/cm³ |
| Ildiz tukchasi parametri | `Imax` | 1.73E-5 | μmol/cm²/s |
| Ildiz tukchasi parametri | `Km` | 2.63E-2 | μmol/cm³ |
| Ildiz tukchasi parametri | `Cmin` | 1.10E-3 | μmol/cm³ |
| Ildiz tukchasi parametri | `r₀` | 5.00E-4 | cm |
| Boshlang‘ich eritma konsentratsiyasi | `Ci` | 1.12E-1 | μmol/cm³ |

Demak, asosiy transport parametrlari hamda ildiz va tukchalar uchun ko‘rsatilgan yutilish parametrlari tajribalar orasida o‘zgarmaydi. Tajribalar, asosan, **Freundlich sorbsiya parametrlari** va geometriyadagi `n` qiymati bilan farqlanadi.

### 2.2. Freundlich sorbsiya parametrlari bo‘yicha farqlar

| Tajriba | Freundlich-b | Freundlich-a | Freundlich-c | `Ci` (μmol/cm³) |
|---|---:|---:|---:|---:|
| Depleted 1 | 188 | 1.0 | 0 | 1.12E-1 |
| Depleted 2 | 62.2 | 0.5 | 0 | 1.12E-1 |
| Depleted 3 | 40.7 | 0.3 | 0 | 1.12E-1 |

Uchala holatda `Freundlich-c` va boshlang‘ich konsentratsiya bir xil. `Freundlich-a` hamda `Freundlich-b` esa birinchi tajribadan uchinchi tajribaga qarab kamayadi. Bu taqqoslashda sorbsiya parametrlaridagi o‘zgarish asosiy farqlardan biridir, biroq uning yakka ta’sirini ajratib ko‘rsatishda quyida qayd etilgan geometriya farqini ham hisobga olish kerak.

### 2.3. Geometriya parametrlari

| Parametr | Depleted 1 | Depleted 2 | Depleted 3 | Birlik / izoh |
|---|---:|---:|---:|---|
| `r₀` (Geometry bo‘limi) | 73 | 73 | 73 | cm |
| `r₁` | 74.8 | 74.8 | 74.8 | cm |
| `n` | 80 | 400 | 400 | hisobotda birlik berilmagan |
| `L₀` | 1 | 1 | 1 | cm |
| `L₁` | 1.00E+0 | 1.00E+0 | 1.00E+0 | cm |
| `k` | 0 | 0 | 0 | d⁻¹, hisobotda “Lin.” deb qayd etilgan |

**Muhim metodik farq:** Depleted 1 hisobotida `n = 80`, Depleted 2 va Depleted 3 hisobotlarida esa `n = 400`. Hisobotda `n` parametrining batafsil ta’rifi berilmagan, shuning uchun uning fizik mazmuni haqida qat’iy xulosa chiqarilmaydi. Shunga qaramay, bu parametr model geometriyasiga kiritilganligi sababli, Depleted 1 natijalarini qolgan ikkita tajriba bilan solishtirganda ushbu farqni albatta hisobga olish lozim.

### 2.4. Ildiz tukchalari uchun `r₁` jadvali

Uchala PDFning 1-sahifasida ildiz tukchalari uchun bir xil jadval berilgan:

| `r` (cm) | `r₁` (cm) |
|---:|---:|
| 0.025 | 5.70E-3 |
| 0.050 | 7.00E-3 |
| 0.075 | 9.90E-3 |
| 0.100 | 1.40E-2 |
| 0.125 | 2.70E-2 |

Birinchi sahifada, shuningdek, taxminan **1 mm** masshtab bilan ko‘rsatilgan aylana shaklidagi sxema mavjud. U uchala hisobotda ham takrorlangan.

---

## 3. Natija ko‘rsatkichlari qanday o‘qiladi?

PDFlarning 2-sahifasidagi natijalar jadvalida vaqt nuqtalari **0, 1, 4 va 7 kun** qilib berilgan. Jadvaldagi asosiy satrlar quyidagicha:

- **Influx** — `μmol/cm²/s` birlikdagi ko‘rsatkich.
- **Inflow** — `μmol/cm/s` birlikdagi ko‘rsatkich.
- **Uptake** — `μmol/cm` birlikdagi yutilish miqdori.
- **Infl.-Hairs** — ildiz tukchalari bilan bog‘liq oqim ko‘rsatkichi (`μmol/cm/s`).
- **Upt.-Hairs** — ildiz tukchalari bilan bog‘liq yutilish miqdori (`μmol/cm`).
- **Infl.-Sum** — jadvalda berilgan yig‘indi oqim (`μmol/cm/s`).
- **Upt.-Sum** — jadvalda berilgan jami yutilish (`μmol/cm`).

Quyida “Root” yoki “Root cyl.” ildiz silindri/ildiz qismi, “Hairs” esa ildiz tukchalari ustuniga mos keladi. Hisobotlarda “Influx” va “Inflow” alohida satrlar hamda turli birliklarda keltirilgan; ularni bitta ko‘rsatkich sifatida aralashtirmaslik kerak.

---

## 4. Depleted 1: Freundlich-a = 1.0, Freundlich-b = 188

### 4.1. Parametrlar va hisoblash sharti

Depleted 1 hisobotida transport va ildiz parametrlarining umumiy qiymatlari saqlangan. Sorbsiya parametrlari `Freundlich-b = 188`, `Freundlich-a = 1`, `Freundlich-c = 0`. Geometriya `r₀ = 73 cm`, `r₁ = 74.8 cm`, `n = 80`, `L₀ = 1 cm`, `L₁ = 1 cm`, `k = 0 d⁻¹` ko‘rinishida berilgan.

### 4.2. Vaqt bo‘yicha asosiy natijalar

| Ko‘rsatkich | Birlik | 0 kun | 1 kun | 4 kun | 7 kun |
|---|---|---:|---:|---:|---:|
| Influx | μmol/cm²/s | 1.40E-5 | 3.61E-6 | 5.28E-7 | 1.66E-7 |
| Inflow | μmol/cm/s | 6.41E-3 | 1.65E-3 | 2.42E-4 | 7.62E-5 |
| Uptake | μmol/cm | 0.00E+0 | 1.43E+2 | 2.06E+2 | 2.25E+2 |
| Infl.-Hairs | μmol/cm/s | 1.08E-2 | 5.63E-3 | 1.91E-3 | 8.89E-4 |
| Upt.-Hairs | μmol/cm | 0.00E+0 | 4.86E+2 | 9.82E+2 | 1.21E+3 |
| Infl.-Sum | μmol/cm/s | 1.72E-2 | 7.28E-3 | 2.16E-3 | 9.65E-4 |
| Upt.-Sum | μmol/cm | 0.00E+0 | 6.29E+2 | 1.19E+3 | 1.44E+3 |

**Kuzatiladigan holatlar:**

1. Ildiz va ildiz tukchalari bo‘yicha oqim ko‘rsatkichlari vaqt o‘tishi bilan pasayadi. Masalan, `Infl.-Sum` 0-kundagi 1.72E-2 dan 7-kundagi 9.65E-4 μmol/cm/s gacha kamayadi.
2. Yutilish esa vaqt davomida ortadi: `Upt.-Sum` 1-kunda 6.29E+2, 4-kunda 1.19E+3 va 7-kunda 1.44E+3 μmol/cm ga yetadi.
3. Ildiz tukchalari hissasi ildiz silindri hissasidan ancha katta. 7-kunda tukchalar bo‘yicha yutilish 1.21E+3 μmol/cm, ildiz bo‘yicha esa 2.25E+2 μmol/cm.
4. 0-kundagi yutilish nolga teng qilib ko‘rsatilgan; bu boshlang‘ich vaqt nuqtasining hisobotdagi natijasidir.

### 4.3. Radial konsentratsiya profili

2-sahifadagi jadvalda radius `73.000 cm` dan `74.686 cm` gacha berilgan. Boshlang‘ich holatda barcha ko‘rsatilgan radiuslarda konsentratsiya 1.12E-1 qiymatga teng. Vaqt o‘tishi bilan radiusning 73 cm ga yaqin qismida konsentratsiya keskin kamayadi; radius kattalashgan sari qiymatlar yana boshlang‘ich darajaga yaqinlashadi.

| Radius (cm) | 0 kun | 1 kun | 4 kun | 7 kun |
|---:|---:|---:|---:|---:|
| 73.000 | 1.12E-1 | 4.95E-3 | 1.45E-3 | 1.30E-3 |
| 73.111 | 1.12E-1 | 8.41E-2 | 3.96E-2 | 2.71E-2 |
| 73.223 | 1.12E-1 | 1.12E-1 | 1.04E-1 | 9.31E-2 |
| 73.334 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.10E-1 |
| 73.446 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.558 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.670 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.782 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.895 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.007 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.120 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.233 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.346 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.459 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.573 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.686 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |

*Izoh: jadvaldagi sonlar PDFning 2-sahifasidagi “Radius / Concentration” jadvalidan olindi. Konsentratsiya uchun alohida birlik ustuni ko‘rsatilmagan; modelning boshlang‘ich `Ci` parametri μmol/cm³ birlikda berilgan.*

### 4.4. O‘sib borayotgan ildiz tizimi bo‘yicha yutilish

2-sahifadagi “Uptake by growing root system” jadvali quyidagi qiymatlarni beradi:

| Ko‘rsatkich | Root cyl. | Hairs | Sum | Birlik |
|---|---:|---:|---:|---|
| Uptake by initial roots (`L₀·Uₜ`) | 2.25E+2 | 1.21E+3 | 1.44E+3 | μmol |
| Uptake by new roots (`Σ(ΔLᵢ Uₜ)`) | 3.69E-13 | 2.05E-12 | 2.42E-12 | μmol |
| Total uptake | 2.25E+2 | 1.21E+3 | 1.44E+3 | μmol |
| Average inflow | 3.73E-4 | 2.01E-3 | 2.38E-3 | μmol/cm/s |
| Average influx | 8.13E-7 | — | — | μmol/cm²/s |

Yangi ildizlar bilan bog‘liq yutilish 10⁻¹²–10⁻¹³ μmol miqyosida, dastlabki ildiz tizimi yutilishiga nisbatan juda kichik. Shu sababli umumiy yutilish deyarli to‘liq dastlabki ildiz tizimi qatoridagi qiymat bilan belgilanadi.

### 4.5. Grafiklar tahlili

- **3-sahifa, “Concentration in solution (Cl/Cli)” grafigi:** gorizontal o‘q radius `r` (cm), vertikal o‘q eritmadagi nisbiy konsentratsiya `Cl/Cli`. 0, 1, 4 va 7 kun egri chiziqlari ildizga yaqin sohada qiymatning kamayishini, tashqi radiusda esa 1 ga yaqinlashishini ko‘rsatadi.
- **3-sahifa, “Inflow” grafigi:** ildiz, tukchalar va ularning yig‘indisi bo‘yicha oqim vaqt davomida pasayadi. Eng katta qiymatlar boshlang‘ich vaqtga to‘g‘ri keladi, keyinchalik chiziqlar nolga yaqinlashadi.
- **4-sahifa, “Uptake” grafigi:** ildiz tukchalari yutilishi ildiz silindri yutilishidan yuqori. Yig‘indi yutilish 7-kunda taxminan 1.44E+3 μmol darajasiga chiqadi.
- **4-sahifa, “Root Hairs (Cl/Cli)” grafigi:** ildiz tukchalari bilan bog‘liq nisbiy konsentratsiya radius oshgani sari ko‘tariladi. Grafikda qiymat taxminan 0.02 atrofidan boshlanib, ko‘rsatilgan radius oralig‘ining oxiriga kelib taxminan 0.15–0.16 gacha yetadi.

---

## 5. Depleted 2: Freundlich-a = 0.5, Freundlich-b = 62.2

### 5.1. Parametrlar va hisoblash sharti

Depleted 2 hisobotida `Freundlich-b = 62.2`, `Freundlich-a = 0.5`, `Freundlich-c = 0`. Transport va ildiz parametrlarining barchasi umumiy jadvaldagi qiymatlarda qoladi. Geometriya `r₀ = 73 cm`, `r₁ = 74.8 cm`, `n = 400`, `L₀ = 1 cm`, `L₁ = 1 cm`, `k = 0 d⁻¹`.

### 5.2. Vaqt bo‘yicha asosiy natijalar

| Ko‘rsatkich | Birlik | 0 kun | 1 kun | 4 kun | 7 kun |
|---|---|---:|---:|---:|---:|
| Influx | μmol/cm²/s | 1.40E-5 | 2.80E-6 | 1.30E-7 | 2.70E-8 |
| Inflow | μmol/cm/s | 6.41E-3 | 1.28E-3 | 5.94E-5 | 1.24E-5 |
| Uptake | μmol/cm | 0.00E+0 | 1.11E+2 | 1.26E+2 | 1.29E+2 |
| Infl.-Hairs | μmol/cm/s | 1.07E-2 | 5.79E-3 | 1.61E-3 | 7.68E-4 |
| Upt.-Hairs | μmol/cm | 0.00E+0 | 5.00E+2 | 9.17E+2 | 1.12E+3 |
| Infl.-Sum | μmol/cm/s | 1.71E-2 | 7.07E-3 | 1.67E-3 | 7.81E-4 |
| Upt.-Sum | μmol/cm | 0.00E+0 | 6.11E+2 | 1.04E+3 | 1.25E+3 |

**Kuzatiladigan holatlar:**

1. `Influx`, `Inflow` va `Infl.-Sum` qiymatlari vaqt bo‘yicha pasayadi. Masalan, `Infl.-Sum` 0-kunda 1.71E-2, 7-kunda esa 7.81E-4 μmol/cm/s.
2. `Upt.-Sum` 1-kunda 6.11E+2, 4-kunda 1.04E+3 va 7-kunda 1.25E+3 μmol/cm ga yetadi.
3. Ildiz tukchalari yutilishi 7-kunda 1.12E+3 μmol/cm bo‘lib, ildiz silindri yutilishidan (1.29E+2 μmol/cm) ancha katta.
4. Bu tajribada ham oqim pasayib borishi bilan jami yutilish to‘planib boradi.

### 5.3. Radial konsentratsiya profili

2-sahifadagi radius jadvali `73.000 cm` dan `74.709 cm` gacha boradi. Ildizga eng yaqin radiuslarda konsentratsiya keskin pasayadi; radius ortishi bilan qiymat boshlang‘ich 1.12E-1 darajasiga yaqinlashadi.

| Radius (cm) | 0 kun | 1 kun | 4 kun | 7 kun |
|---:|---:|---:|---:|---:|
| 73.000 | 1.12E-1 | 1.89E-3 | 1.16E-3 | 1.13E-3 |
| 73.089 | 1.12E-1 | 5.16E-2 | 1.86E-2 | 1.30E-2 |
| 73.178 | 1.12E-1 | 1.08E-1 | 7.83E-2 | 6.28E-2 |
| 73.267 | 1.12E-1 | 1.12E-1 | 1.04E-1 | 9.36E-2 |
| 73.357 | 1.12E-1 | 1.12E-1 | 1.11E-1 | 1.07E-1 |
| 73.446 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.11E-1 |
| 73.535 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.625 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.715 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.805 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.895 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.985 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.075 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.165 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.255 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.346 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.436 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.527 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.618 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.709 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.11E-1 |

### 5.4. O‘sib borayotgan ildiz tizimi bo‘yicha yutilish

| Ko‘rsatkich | Root cyl. | Hairs | Sum | Birlik |
|---|---:|---:|---:|---|
| Uptake by initial roots (`L₀·Uₜ`) | 1.29E+2 | 1.12E+3 | 1.25E+3 | μmol |
| Uptake by new roots (`Σ(ΔLᵢ Uₜ)`) | 2.56E-13 | 2.05E-12 | 2.30E-12 | μmol |
| Total uptake | 1.29E+2 | 1.12E+3 | 1.25E+3 | μmol |
| Average inflow | 2.14E-4 | 1.84E-3 | 2.06E-3 | μmol/cm/s |
| Average influx | 4.67E-7 | — | — | μmol/cm²/s |

Yangi ildizlarning jadvaldagi hissasi juda kichik. Umumiy yutilishning asosiy qismi dastlabki ildizlar va ayniqsa ildiz tukchalari hisobiga to‘g‘ri keladi.

### 5.5. Grafiklar tahlili

- **3-sahifa, “Concentration in solution (Cl/Cli)” grafigi:** 0, 1, 4 va 7 kun uchun radial konsentratsiya nisbatlari ko‘rsatilgan. Ildiz yaqinida nisbat past, tashqi tomonda esa 1 ga yaqin. Egri chiziqlar o‘zaro farqlanadi, lekin katta radiuslarda bir-biriga yaqinlashadi.
- **3-sahifa, “Inflow” grafigi:** ildiz, tukchalar va jami oqimning barchasi vaqt o‘tishi bilan kamayadi. Tukchalar egri chizig‘i ildiz silindri egri chizig‘idan yuqoriroq.
- **4-sahifa, “Uptake” grafigi:** jami yutilish 7-kunga kelib taxminan 1.25E+3 μmol; tukchalar yutilishi ildiz yutilishidan sezilarli ustun.
- **4-sahifa, “Root Hairs (Cl/Cli)” grafigi:** o‘qlar mavjud, biroq ko‘rinadigan chiziq yoki nuqtalar chizilmagan. Shu sababli bu grafikdan miqdoriy xulosa chiqarib bo‘lmaydi.

---

## 6. Depleted 3: Freundlich-a = 0.3, Freundlich-b = 40.7

### 6.1. Parametrlar va hisoblash sharti

Depleted 3 hisobotida `Freundlich-b = 40.7`, `Freundlich-a = 0.3`, `Freundlich-c = 0`. Boshqa transport va ildiz parametrlari Depleted 1 hamda Depleted 2 bilan bir xil. Geometriya `r₀ = 73 cm`, `r₁ = 74.8 cm`, `n = 400`, `L₀ = 1 cm`, `L₁ = 1 cm`, `k = 0 d⁻¹`.

### 6.2. Vaqt bo‘yicha asosiy natijalar

| Ko‘rsatkich | Birlik | 0 kun | 1 kun | 4 kun | 7 kun |
|---|---|---:|---:|---:|---:|
| Influx | μmol/cm²/s | 1.40E-5 | 2.22E-6 | 1.14E-7 | 2.32E-8 |
| Inflow | μmol/cm/s | 6.41E-3 | 1.02E-3 | 5.21E-5 | 1.07E-5 |
| Uptake | μmol/cm | 0.00E+0 | 8.79E+1 | 1.01E+2 | 1.04E+2 |
| Infl.-Hairs | μmol/cm/s | 1.07E-2 | 4.98E-3 | 1.33E-3 | 6.57E-4 |
| Upt.-Hairs | μmol/cm | 0.00E+0 | 4.30E+2 | 7.74E+2 | 9.45E+2 |
| Infl.-Sum | μmol/cm/s | 1.71E-2 | 5.99E-3 | 1.38E-3 | 6.68E-4 |
| Upt.-Sum | μmol/cm | 0.00E+0 | 5.18E+2 | 8.76E+2 | 1.05E+3 |

**Kuzatiladigan holatlar:**

1. `Influx` 0-kundagi 1.40E-5 dan 7-kundagi 2.32E-8 μmol/cm²/s gacha kamayadi.
2. `Infl.-Sum` 1.71E-2 dan 6.68E-4 μmol/cm/s gacha kamayadi.
3. `Upt.-Sum` esa 1-kunda 5.18E+2, 4-kunda 8.76E+2 va 7-kunda 1.05E+3 μmol/cm qiymatiga yetadi.
4. Ildiz tukchalari hissasi bunda ham ildiz silindri hissasidan yuqori: 7-kunda mos ravishda 9.45E+2 va 1.04E+2 μmol/cm.

### 6.3. Radial konsentratsiya profili

| Radius (cm) | 0 kun | 1 kun | 4 kun | 7 kun |
|---:|---:|---:|---:|---:|
| 73.000 | 1.12E-1 | 1.72E-3 | 1.16E-3 | 1.13E-3 |
| 73.089 | 1.12E-1 | 3.96E-2 | 1.48E-2 | 1.05E-2 |
| 73.178 | 1.12E-1 | 1.01E-1 | 6.68E-2 | 5.29E-2 |
| 73.267 | 1.12E-1 | 1.11E-1 | 9.61E-2 | 8.29E-2 |
| 73.357 | 1.12E-1 | 1.12E-1 | 1.08E-1 | 9.95E-2 |
| 73.446 | 1.12E-1 | 1.12E-1 | 1.11E-1 | 1.07E-1 |
| 73.535 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.10E-1 |
| 73.625 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.715 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.805 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.895 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 73.985 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.075 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.165 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.255 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.346 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.436 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.527 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.12E-1 |
| 74.618 | 1.12E-1 | 1.12E-1 | 1.12E-1 | 1.11E-1 |
| 74.709 | 1.12E-1 | 1.12E-1 | 1.11E-1 | 1.11E-1 |

### 6.4. O‘sib borayotgan ildiz tizimi bo‘yicha yutilish

| Ko‘rsatkich | Root cyl. | Hairs | Sum | Birlik |
|---|---:|---:|---:|---|
| Uptake by initial roots (`L₀·Uₜ`) | 1.04E+2 | 9.45E+2 | 1.05E+3 | μmol |
| Uptake by new roots (`Σ(ΔLᵢ Uₜ)`) | 1.99E-13 | 1.82E-12 | 2.02E-12 | μmol |
| Total uptake | 1.04E+2 | 9.45E+2 | 1.05E+3 | μmol |
| Average inflow | 1.72E-4 | 1.56E-3 | 1.73E-3 | μmol/cm/s |
| Average influx | 3.75E-7 | — | — | μmol/cm²/s |

Yangi ildizlar hisobiga qo‘shilgan yutilish 10⁻¹²–10⁻¹³ μmol darajasida va umumiy natijaga amalda juda kichik hissa qo‘shadi. 7-kun holatida ildiz tukchalari jami yutilishning asosiy qismini tashkil qiladi.

### 6.5. Grafiklar tahlili

- **3-sahifa, “Concentration in solution (Cl/Cli)” grafigi:** ildiz yaqinida nisbiy konsentratsiya pasayadi, masofa ortishi bilan 1 ga yaqinlashadi. 0, 1, 4 va 7 kun egri chiziqlari vaqt davomida radial profil qanday o‘zgarganini ko‘rsatadi.
- **3-sahifa, “Inflow” grafigi:** ildiz, tukchalar va yig‘indi oqim ko‘rsatkichlari vaqt o‘tishi bilan pasayadi. Ildiz tukchalari oqimi ildiz silindri oqimidan yuqoriroq.
- **4-sahifa, “Uptake” grafigi:** jami yutilish 7-kunda taxminan 1.05E+3 μmol, shundan asosiy qismi ildiz tukchalariga to‘g‘ri keladi.
- **4-sahifa, “Root Hairs (Cl/Cli)” grafigi:** koordinata o‘qlari ko‘rsatilgan, lekin chizilgan ma’lumotlar egri chizig‘i yoki nuqtalar mavjud emas. Grafikdan aniq qiymat chiqarib bo‘lmaydi.

---

## 7. Uchala tajribaning bevosita taqqoslanishi

### 7.1. 7-kundagi umumiy yutilish

| Ko‘rsatkich (7-kun) | Depleted 1 | Depleted 2 | Depleted 3 |
|---|---:|---:|---:|
| Ildiz yutilishi, `Uptake` (μmol/cm) | 2.25E+2 | 1.29E+2 | 1.04E+2 |
| Tukchalar yutilishi, `Upt.-Hairs` (μmol/cm) | 1.21E+3 | 1.12E+3 | 9.45E+2 |
| Jami yutilish, `Upt.-Sum` (μmol/cm) | 1.44E+3 | 1.25E+3 | 1.05E+3 |
| O‘sib boruvchi ildiz tizimi jadvalidagi jami yutilish (μmol) | 1.44E+3 | 1.25E+3 | 1.05E+3 |

7-kundagi jami yutilish bo‘yicha tartib:

**Depleted 1 (1.44E+3) > Depleted 2 (1.25E+3) > Depleted 3 (1.05E+3).**

Depleted 2 ning jami yutilishi Depleted 1 qiymatining taxminan 86.8 foiziga, Depleted 3 esa taxminan 72.9 foiziga teng. Boshqacha aytganda, Depleted 1 natijasi Depleted 2 va Depleted 3 natijalaridan mos ravishda kattaroq.

### 7.2. Yutilishda ildiz tukchalarining ulushi

7-kundagi jadval qiymatlari asosida ildiz tukchalari ulushi taxminan quyidagicha:

| Tajriba | Tukchalar yutilishi / jami yutilish | Tukchalar ulushi | Ildiz silindri ulushi (taxminan) |
|---|---:|---:|---:|
| Depleted 1 | 1.21E+3 / 1.44E+3 | 84.0% | 15.6% |
| Depleted 2 | 1.12E+3 / 1.25E+3 | 89.6% | 10.3% |
| Depleted 3 | 9.45E+2 / 1.05E+3 | 90.0% | 9.9% |

Jadvaldan ko‘rinadiki, har uchala holatda ham ildiz tukchalari jami yutilishning katta qismini ta’minlaydi. Freundlich-a va Freundlich-b qiymatlari kamayib borgan ikki keyingi holatda (Depleted 2 va 3) tukchalar ulushi jami yutilishning qariyb 90 foiziga yetadi. Foizlar hisobotdagi yaxlitlangan sonlardan hisoblanganligi sababli yig‘indilar 100 foizdan ozgina farq qilishi mumkin.

### 7.3. Jami oqimning vaqt bo‘yicha o‘zgarishi

| Tajriba | 0 kun `Infl.-Sum` | 1 kun | 4 kun | 7 kun | Birlik |
|---|---:|---:|---:|---:|---|
| Depleted 1 | 1.72E-2 | 7.28E-3 | 2.16E-3 | 9.65E-4 | μmol/cm/s |
| Depleted 2 | 1.71E-2 | 7.07E-3 | 1.67E-3 | 7.81E-4 | μmol/cm/s |
| Depleted 3 | 1.71E-2 | 5.99E-3 | 1.38E-3 | 6.68E-4 | μmol/cm/s |

Boshlang‘ich jami oqim uchala holatda ham deyarli bir xil — 1.71E-2–1.72E-2 μmol/cm/s. Biroq keyingi kunlarda qiymatlar farqlana boshlaydi. 7-kunda Depleted 1 ning jami oqimi eng yuqori, Depleted 3 ning oqimi esa eng past.

### 7.4. O‘rtacha oqim va o‘rtacha influx

“O‘sib borayotgan ildiz tizimi” jadvallarida keltirilgan o‘rtacha qiymatlar:

| Ko‘rsatkich | Depleted 1 | Depleted 2 | Depleted 3 | Birlik |
|---|---:|---:|---:|---|
| Average inflow — Root cyl. | 3.73E-4 | 2.14E-4 | 1.72E-4 | μmol/cm/s |
| Average inflow — Hairs | 2.01E-3 | 1.84E-3 | 1.56E-3 | μmol/cm/s |
| Average inflow — Sum | 2.38E-3 | 2.06E-3 | 1.73E-3 | μmol/cm/s |
| Average influx | 8.13E-7 | 4.67E-7 | 3.75E-7 | μmol/cm²/s |

Depleted 1 dan Depleted 3 ga o‘tganda o‘rtacha yig‘indi inflow ham, o‘rtacha influx ham kamayadi. Depleted 1 ning o‘rtacha influx qiymati Depleted 2 nikidan qariyb 1.74 marta, Depleted 3 nikidan qariyb 2.17 marta katta.

### 7.5. Radial konsentratsiya bo‘yicha solishtirish

Uchala tajribada boshlang‘ich radius bo‘yicha konsentratsiya 1.12E-1 dan boshlanadi. Keyingi vaqtlarda `r = 73 cm` nuqtasida konsentratsiya quyidagicha:

| Tajriba | 0 kun | 1 kun | 4 kun | 7 kun |
|---|---:|---:|---:|---:|
| Depleted 1 | 1.12E-1 | 4.95E-3 | 1.45E-3 | 1.30E-3 |
| Depleted 2 | 1.12E-1 | 1.89E-3 | 1.16E-3 | 1.13E-3 |
| Depleted 3 | 1.12E-1 | 1.72E-3 | 1.16E-3 | 1.13E-3 |

Ildizdan biroz uzoqroq nuqtalarda ham farq kuzatiladi. Masalan, radius 73.178–73.223 cm atrofida 1, 4 va 7 kunlik qiymatlar tajribalar orasida sezilarli farqlanadi. Har bir tajribada tashqi radiuslarga qarab konsentratsiya 1.12E-1 boshlang‘ich qiymatiga yaqinlashadi.

**Taqqoslash cheklovi:** Depleted 1 radius jadvalida nuqtalar oralig‘i taxminan 0.111 cm, Depleted 2 va 3 da esa taxminan 0.089 cm. Bundan tashqari, `n` ham 80 va 400 qilib farqlangan. Shuning uchun radial profilning nuqtama-nuqta taqqoslanishi to‘liq bir xil hisoblash to‘rida olingan natijalar taqqoslanishi emas.

---

## 8. Grafiklarni umumlashtirilgan talqin qilish

Uchala hisobotdagi grafiklar bir-birini to‘ldiradi:

1. **“Concentration in solution (Cl/Cli)”** — ildizdan radial masofa bo‘yicha eritmadagi nisbiy konsentratsiya qanday o‘zgarishini ko‘rsatadi. Ildizga yaqin joyda konsentratsiya kamayadi; radius ortishi bilan boshlang‘ich darajaga, ya’ni nisbiy ko‘rsatkich 1 ga yaqinlashadi.
2. **“Inflow”** — ildiz, ildiz tukchalari va ularning yig‘indisi bo‘yicha oqim vaqt o‘tishi bilan pasayishini ko‘rsatadi. Dastlabki vaqtda oqim katta, keyin kamayadi.
3. **“Uptake”** — vaqt bo‘yicha to‘plangan yutilish ortib borishini ko‘rsatadi. Uchala holatda ham tukchalar chizig‘i ildiz chizig‘idan ancha yuqori, jami yutilish esa ikkala hissadan tashkil topadi.
4. **“Root Hairs (Cl/Cli)”** — Depleted 1 da egri chiziq mavjud va nisbiy konsentratsiya radius bilan ortadi. Depleted 2 va Depleted 3 hisobotlarida ushbu grafikning koordinata o‘qlari bosilgan, ammo ma’lumot egri chizig‘i ko‘rinmaydi.

Shu tariqa grafiklardan olinadigan asosiy umumiy xulosa sonli jadvallardagi natijalarga mos keladi: oqim vaqt o‘tishi bilan pasayadi, yig‘ilgan yutilish esa ortadi; yutilishning katta qismi ildiz tukchalari hissasiga to‘g‘ri keladi.

---

## 9. Umumiy xulosalar

1. **Uchala tajribaning umumiy modeli bir xil shartlarda tuzilgan.** Transport parametrlari, ildiz va ildiz tukchalari uchun berilgan `Imax`, `Km`, `Cmin`, boshlang‘ich konsentratsiya hamda geometriyaning ko‘p parametrlari o‘zgarmaydi.
2. **Asosiy parametr farqi Freundlich sorbsiya ko‘rsatkichlarida.** Depleted 1 da `a = 1`, `b = 188`; Depleted 2 da `a = 0.5`, `b = 62.2`; Depleted 3 da `a = 0.3`, `b = 40.7`. `c = 0` barcha holatlarda bir xil.
3. **Geometriyada ham farq bor.** Depleted 1 uchun `n = 80`, Depleted 2 va 3 uchun `n = 400`. Shu sababli natijalardagi barcha tafovutlarni faqat Freundlich parametrlariga bog‘lash to‘g‘ri bo‘lmaydi.
4. **Jami yutilish uchala holatda ham vaqt bilan ko‘payadi.** 7-kunda eng katta jami yutilish Depleted 1 da (1.44E+3), keyin Depleted 2 da (1.25E+3), eng kichik qiymat Depleted 3 da (1.05E+3).
5. **Ildiz tukchalari asosiy yutilish qismini ta’minlaydi.** 7-kunda tukchalar ulushi Depleted 1 da taxminan 84.0%, Depleted 2 da 89.6%, Depleted 3 da 90.0%.
6. **Oqim ko‘rsatkichlari vaqt o‘tishi bilan kamayadi.** Bu holat `Influx`, `Inflow`, `Infl.-Hairs` va `Infl.-Sum` satrlarida yaqqol ko‘rinadi.
7. **Radial konsentratsiya ildiz yaqinida eng ko‘p kamayadi.** Ildizdan uzoqlashgan sari konsentratsiya boshlang‘ich `Ci = 1.12E-1 μmol/cm³` qiymatiga yaqinlashadi.
8. **Yangi ildizlar hissasi juda kichik.** “Uptake by new roots” qiymatlari barcha tajribalarda 10⁻¹²–10⁻¹³ μmol atrofida, jami yutilish esa asosan dastlabki ildizlar va ildiz tukchalari hisobiga shakllangan.
9. **Grafiklar va jadvallar o‘zaro mos tendensiyani ko‘rsatadi.** Oqim kamayishi bilan to‘plangan yutilish ko‘payadi; tukchalar ko‘rsatkichlari ildiz silindri ko‘rsatkichlaridan katta.

### Yakuniy taqqoslovchi fikr

Berilgan uchta “Depleted” model natijasida **Depleted 1 eng yuqori jami yutilish va o‘rtacha oqim qiymatlarini**, **Depleted 3 esa eng past qiymatlarni** ko‘rsatadi. Depleted 2 ko‘rsatkichlari odatda ushbu ikki holat oralig‘ida joylashadi. Biroq buni faqat Freundlich-a yoki Freundlich-b parametrlarining ta’siri deb qat’iy aytib bo‘lmaydi, chunki Depleted 1 dagi `n` qiymati qolgan ikki tajribadan farq qiladi.

---

## 10. E’tibor berilishi kerak bo‘lgan cheklovlar

- Hisobotlarda `D_L`, `θ`, `f`, `v₀`, `n` va boshqa ayrim belgilar uchun to‘liq fizik izoh yoki formulalar keltirilmagan. Ushbu hujjatda ular asl nomi bilan saqlandi.
- “Concentration in solution (Cl/Cli)” grafiklari nisbiy nisbatni (`Cl/Cli`) ko‘rsatadi, 2-sahifadagi “Radius / Concentration” jadvallari esa sonli konsentratsiya qiymatlarini beradi. Bu ikki ko‘rinish bir xil formatdagi ma’lumot emas.
- Depleted 2 va Depleted 3 hisobotlaridagi “Root Hairs (Cl/Cli)” grafiklarida chiziq yo‘q; ularni nol qiymat deb talqin qilish mumkin emas. Bu faqat grafikda ma’lumot chizilmaganini anglatadi.
- `n` qiymati va radial jadvaldagi nuqtalar soni Depleted 1 hamda Depleted 2/3 o‘rtasida farq qiladi. Natijalarni to‘liq teng sharoitdagi tajribalar sifatida qabul qilishdan oldin ushbu farq tekshirilishi kerak.
- Yutilish foizlari hisobotlarda yaxlitlangan sonlardan hisoblandi; foizlar taxminiy.

---

## 11. Manba sahifalari bo‘yicha yo‘riqnoma

| Manba PDF | 1-sahifa | 2-sahifa | 3-sahifa | 4-sahifa |
|---|---|---|---|---|
| Depleted 1 with root hairs.pdf | Umumiy transport, sorbsiya, ildiz va geometriya parametrlari; `r₁` jadvali | Vaqt natijalari, radial konsentratsiya jadvali, o‘suvchi ildiz tizimi yutilishi | `Cl/Cli` radial profili va inflow grafigi | Uptake va Root Hairs (`Cl/Cli`) grafiklari |
| Depleted 2 with root hairs a=0,5.pdf | Parametrlar; `a=0.5`, `b=62.2`; `r₁` jadvali | Vaqt natijalari, radial konsentratsiya jadvali, o‘suvchi ildiz tizimi yutilishi | `Cl/Cli` radial profili va inflow grafigi | Uptake grafigi; Root Hairs (`Cl/Cli`) o‘qlari, chiziqsiz |
| Depleted 3 with root hairs.pdf | Parametrlar; `a=0.3`, `b=40.7`; `r₁` jadvali | Vaqt natijalari, radial konsentratsiya jadvali, o‘suvchi ildiz tizimi yutilishi | `Cl/Cli` radial profili va inflow grafigi | Uptake grafigi; Root Hairs (`Cl/Cli`) o‘qlari, chiziqsiz |

---

**Hujjat yakuni.** Ushbu Markdown fayl uchta PDFda berilgan parametrlar, sonli jadvallar va grafiklarning mazmunini yagona tahliliy tuzilma ostida jamlaydi.
