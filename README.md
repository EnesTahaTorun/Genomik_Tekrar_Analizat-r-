# 🧬 Genomik Tekrar Analizörü

> Modern bioinformatik aracı: DNA dizilerinde tekrarlı bölgeler, motifler, ORF tespiti ve protein analizi yapan kapsamlı masaüstü uygulaması.

![Python](https://img.shields.io/badge/Python-3.9%2B-blue)
![GUI](https://img.shields.io/badge/GUI-CustomTkinter-purple)
![License](https://img.shields.io/badge/License-MIT-green)

---

## 🎯 Özellikler

### 9 Farklı Tekrar Algoritması
- 🔴 **SSR / Mikrosatellit** — 1-6 bp birim tekrarları (DNA parmak izi, hastalık tarama)
- 🟠 **Minisatellit / VNTR** — 10-100 bp birim tekrarları (telomer dahil)
- 🟣 **LCR (Düşük Karmaşıklı Bölge)** — Shannon entropi tabanlı
- 🟢 **Inverted Repeat** — Stem-loop yapıları, transpozon TIR'ları
- 🟡 **Palindrom + RE Bölgeleri** — 14 yaygın restriksiyon enzim
- 🔵 **Interspersed (160+ motif)** — Alu, LINE, LTR, CRISPR, hastalık tekrarları
- 🟤 **Dispersed Repeat** — BLAST-benzeri Seed & Extend
- 🩷 **Segmental Duplikasyon** — 1+ kb büyük blok kopyaları
- 🩵 **ORF / Protein Analizi** — 6 reading frame, MW, pI, GRAVY, AA kompozisyonu

### Akıllı Yorumlama Sistemi
- 🔬 **5 Katmanlı Protein Analizi:**
  - Protein tipi tahmini (histon, membran, DNA bağlayıcı vs.)
  - Hastalık riski taraması (Poly-Q, Poly-A, agregasyon)
  - Lokalizasyon tahmini (çekirdek, sitozol, membran)
  - Olası fonksiyonlar
  - Doğrulama önerileri
- 📊 **Otomatik Biyolojik Yorumlar** — Her grafik altında Türkçe açıklama

### Çoklu FASTA Karşılaştırma
- 📊 Yan yana karşılaştırma tablosu
- 🗺️ Yan yana track view (korunmuş bölgeler vurgulu)
- 🧬 Çoklu hizalama (MSA) + kodon analizi (sinonim/non-sinonim)
- 🔬 Akıllı evrimsel çıkarım (yakın akraba/uzak/farklı domain)

### Profesyonel Çıktılar
- 📄 PDF Rapor (ReportLab — kapak, yönetici özeti, grafikler)
- 💾 CSV / FASTA dışa aktarma
- ⚡ Multi-thread paralel hesaplama (4 worker)

### 3 Katmanlı Yardım Sistemi
- ⓘ Tooltip ipuçları (35+ parametre)
- 📚 Detaylı yardım sekmesi (30+ konu)
- 🎬 Pratik bioinformatik senaryolar (adli tıp, hastalık tarama, klonlama)

---

## 🚀 Kurulum

### Gereksinimler
- Python 3.9 veya üstü
- Windows / macOS / Linux

### Kütüphaneler

```bash
pip install biopython numpy scipy matplotlib customtkinter pyahocorasick pillow reportlab
```

### Çalıştırma

```bash
git clone https://github.com/KULLANICI-ADIN/Genomik_Tekrar_Analizat-r-.git
cd Genomik_Tekrar_Analizat-r-
python main.py
```

---

## 🎬 Hızlı Başlangıç

1. **FASTA Dosyası Yükle** butonuna bas → bir DNA dizisi seç
   - Test için: NCBI'den TP53 geni indir (~20 KB)
2. **Motif Listesi Yükle** → `motifs.json` seç
3. **▶ ANALİZİ BAŞLAT** butonuna bas
4. Sonuçları sekmelerde incele:
   - 📋 Sonuçlar Tablosu (filtre + arama)
   - 🗺️ Track View (genel manzara)
   - 📈 Entropi Profili (LCR bölgeleri)
   - 🥧 Tür Dağılımı
   - 🧬 Motif Kategorileri
   - 🩵 Protein Analizi (5 katmanlı yorum)
   - 🌐 Çoklu Karşılaştırma
5. **📄 PDF RAPOR OLUŞTUR** ile profesyonel rapor al

---

## 🧪 Pratik Senaryolar

### Adli Tıp Senaryosu
SSR tekrarlarından STR profili çıkar (CODIS sistemi).

### Hastalık Taraması
Huntington, Frajil X, Friedreich gibi trinükleotit genişlemelerini tespit et.

### Evrimsel Analiz
Çoklu tür karşılaştırması ile filogenetik yakınlık çıkar.

### Klonlama
Restriksiyon enzim bölgeleri analiz ederek vektör hazırla.

---

## 📂 Proje Yapısı

```
genomik-tekrar-analizoru/
├── main.py                    # Uygulama giriş noktası
├── gui_main.py                # Ana arayüz (CustomTkinter)
├── repeat_objects.py          # Veri sınıfları
├── sequence_cleaner.py        # FASTA okuma
├── analysis_engine.py         # 9 algoritma
├── protein_analyzer.py        # MW, pI, GRAVY hesaplama
├── protein_interpreter.py     # 5 katmanlı akıllı yorum
├── main_controller.py         # Multi-thread orkestratör
├── report_generator.py        # PDF rapor üretici
├── help_database.py           # Tooltip + yardım metinleri
├── help_extras.py             # Ek yardım konuları
├── comparison_engine.py       # Çoklu FASTA karşılaştırma
└── motifs.json                # 160+ motif veritabanı
```

---

## 🎨 Renk Kodları

Her tekrar türünün kendine özgü rengi:

| Tip | Renk | Kod |
|-----|------|-----|
| SSR | 🔴 Kırmızı | `#E74C3C` |
| Minisatellit | 🟠 Turuncu | `#F39C12` |
| LCR | 🟣 Mor | `#9B59B6` |
| Interspersed | 🔵 Mavi | `#3498DB` |
| Inverted | 🟢 Yeşil | `#2ECC71` |
| Palindrome | 🟡 Sarı | `#F1C40F` |
| Dispersed | 🟤 Koyu Turuncu | `#E67E22` |
| Segmental | 🩷 Pembe | `#FF6B9D` |
| ORF | 🩵 Cyan | `#00D9FF` |

---

## 🛠️ Teknik Detaylar

- **GUI Framework:** CustomTkinter (modern dark theme)
- **Hesaplama:** NumPy + SciPy
- **Görselleştirme:** Matplotlib
- **Motif Eşleştirme:** Aho-Corasick (pyahocorasick)
- **PDF:** ReportLab
- **Paralel İşlem:** ThreadPoolExecutor (4 worker)

---

## 📚 Bilimsel Arka Plan

Bu uygulama şu klasik biyoinformatik araçlarının metodolojisini taklit eder:
- **BLAST** (Altschul et al., 1990) — Seed & Extend
- **DustMasker** — LCR maskeleme
- **RepeatMasker** — Tekrar tespiti
- **EMBOSS pepstats** — Protein özellikleri

---

## 📜 Lisans

MIT License — özgürce kullanabilir, değiştirebilir, paylaşabilirsin.

---

## 👨‍💻 Geliştirici

Bu proje bir biyoloji öğrencisi tarafından, biyoinformatik öğrenirken geliştirilmiştir.

**Eğer faydalı bulduysan ⭐ vermeyi unutma!**

---

## ⚠️ Not

Bu uygulama **eğitim ve araştırma** amaçlıdır. Klinik tanı için sertifikalı laboratuvar testleri gereklidir.
