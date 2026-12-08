# Analisis TF-μSR λ-(BETS)₂GaCl₄

| | |
|---|---|
| **Nama** | Yafi Zainul Muttaqin |
| **NIM** | 10223017 |
| **Mata Kuliah** | FI4172 Topik Khusus Fisika Sains Data |

Repo ini berisi kode dan hasil tugas FI4172. Isinya analisis data μSR medan transversal (150 G) untuk superkonduktor organik λ-(BETS)₂GaCl₄. Yang dikerjakan: fit spektrum asimetri di tiap suhu, plot σ(T), lalu menentukan T_c dan kedalaman penetrasi λ(0).

## Isi repo
- `analisis_muSR.py`: kode utama
- `fig1_spektrum.png`: contoh spektrum dan hasil fit di 0,265 K dan 10 K
- `fig2_sigma_T.png`: σ(T) untuk bunching 1/3/5 dan σ_sc(T)
- `hasil_fit.csv`: tabel hasil fit per suhu

## Hasil singkat
- σ_n ≈ 0,062 μs⁻¹ (dari data T ≥ 6 K)
- Fit dengan p bebas: σ_sc(0) ≈ 0,090 μs⁻¹, T_c ≈ 7,0 K, p ≈ 1,5
- Fit two-fluid (p = 4): T_c ≈ 5,75 K, tapi χ²_r lebih buruk
- λ(0) ≈ 1,1 μm

## Cara menjalankan

```
pip install -r requirements.txt
python analisis_muSR.py --data "path/ke/lambda-Ga_forBRIN" --out .
```

Folder data harus berisi `data_b1`, `data_b3`, dan `data_b5`. Data tidak ikut diupload ke repo ini.

---
Dikerjakan oleh Yafi Zainul Muttaqin (10223017) untuk tugas FI4172.
