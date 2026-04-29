"""
help_extras.py — EK YARDIM KONULARI
Adım 8 yardım sistemini BOZMADAN, üstüne yeni konular ekler.

KULLANIM:
gui_main.py'de help_database import'undan SONRA bu satırı ekle:

    from help_database import TOPICS, TOOLTIPS
    from help_extras import EXTRA_TOPICS
    TOPICS.update(EXTRA_TOPICS)

Bu sayede mevcut 18 konu + 12 yeni konu = 30 konu olur.
"""

EXTRA_TOPICS = {

    # ═══════════════════════════════════════════════════════════════════════
    # PRATİK SENARYO: İLK KULLANIM
    # ═══════════════════════════════════════════════════════════════════════

    "ilk_kullanim_senaryosu": {
        "category": "🚀 Başlangıç",
        "title": "İlk Analizin: Adım Adım",
        "icon": "🎬",
        "content": """
**Senaryo: TP53 (tümör süpresörü) genini analiz et**

═══════════════════════════════════════════

**ADIM 1: FASTA İndir**

NCBI: https://www.ncbi.nlm.nih.gov/
1. Arama: `human TP53 gene`
2. Nucleotide → ilk sonuç (NM_000546)
3. Send to → File → Format: FASTA → Create File
4. Dosya: ~20 KB

═══════════════════════════════════════════

**ADIM 2: Uygulamaya Yükle**

1. **FASTA Dosyası Yükle** butonuna bas
2. ✓ sequence.fasta — yeşil onay
3. Üstteki kartlar:
   - Uzunluk: ~20.000 bp
   - GC: ~%45-50

═══════════════════════════════════════════

**ADIM 3: Motif Yükle**

1. **Motif Listesi Yükle**
2. `motifs.json` seç
3. "✓ 160 motif, 17 kategori"

═══════════════════════════════════════════

**ADIM 4: Analizi Başlat**

▶ ANALİZİ BAŞLAT (yeşil buton)
~5-10 saniyede biter (20 KB için).

═══════════════════════════════════════════

**ADIM 5: İncele**

🗺️ **Track View** — genel manzara
🩵 **Protein Analizi** — TP53 ~393 AA
   - pI ~6.5-7.0
   - MW ~43.000 Da
🥧 **Tür Dağılımı** — hangi tür baskın
📈 **Entropi** — LCR az olmalı

═══════════════════════════════════════════

**ADIM 6: PDF Rapor**

📄 PDF RAPOR OLUŞTUR butonuna bas:
- Kapak sayfası
- Yönetici özeti
- Track view + grafikler
- Biyolojik yorumlar

═══════════════════════════════════════════

**ADIM 7: Sun**

✓ "9 farklı algoritma kullandım"
✓ "İstatistiksel anlamlılık (Z, P) hesaplandı"
✓ "6 reading frame tarandı"
✓ "160+ motif veritabanı taraması"

🎓 A+ analiz hazır!
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # SSR DETAYLI
    # ═══════════════════════════════════════════════════════════════════════

    "ssr_detay_genis": {
        "category": "🧬 Tekrar Türleri",
        "title": "SSR — Çok Detaylı",
        "icon": "🔴",
        "content": """
**SSR (Simple Sequence Repeat)**

═══════════════════════════════════════════

**📐 GÖRSEL YAPI**

```
Mononükleotit:  AAAAAAAAAAAA    (A)12
Dinükleotit:    CACACACACACA    (CA)6
Trinükleotit:   CAGCAGCAGCAG    (CAG)4
Tetranükleotit: GATAGATAGATA    (GATA)3
```

═══════════════════════════════════════════

**🏥 TRİNÜKLEOTİT HASTALIKLARI**

| Hastalık | Tekrar | Normal | Hasta |
|----------|--------|--------|-------|
| Huntington | (CAG)n | <26 | >39 |
| Frajil X | (CGG)n | <50 | >200 |
| Friedreich | (GAA)n | <30 | >70 |
| Myotonik | (CTG)n | <35 | >50 |
| SBMA | (CAG)n | <35 | >38 |
| SCA1 | (CAG)n | <39 | >41 |

**Mekanizma:** Replikasyonda polimeraz "kayar" → ekstra kopya

═══════════════════════════════════════════

**🔬 ADLİ TIP — STR / CODIS**

FBI'ın 13 standart STR locus:
- TPOX, CSF1PO, D3S1358, FGA, D5S818
- D7S820, D8S1179, TH01, vWA
- D13S317, D16S539, D18S51, D21S11

Her insanın benzersiz profili → 1 trilyonda 1 yanılma

**Tarihçe:**
- 1989: Litt & Luty — ilk dinükleotit STR
- 1995: O.J. Simpson davası
- 2007: 13 CODIS standartlaştı

═══════════════════════════════════════════

**⚙️ PARAMETRE TAVSİYELERİ**

| Senaryo | Min | Max | Kopya |
|---------|-----|-----|-------|
| Standart | 1 | 6 | 3 |
| Güçlü SSR | 2 | 4 | 5 |
| Hastalık | 3 | 3 | 8+ |
| Adli tıp | 4 | 4 | 5 |

═══════════════════════════════════════════

**💡 PRATİK SENARYO**

**"Huntington tara"**
1. Min/Max birim: 3
2. Min kopya: 30+
3. Filtre: "CAG"
4. ≥35 → şüpheli, doktora!
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # ORF DETAYLI
    # ═══════════════════════════════════════════════════════════════════════

    "orf_detay": {
        "category": "🩵 Protein Analizi",
        "title": "ORF — Detaylı Anlatım",
        "icon": "📖",
        "content": """
**ORF (Open Reading Frame)**

═══════════════════════════════════════════

**📐 ORF YAPISI**

```
DNA → mRNA → PROTEİN

5'─[5'UTR]─ATG─[kodlayıcı]─STOP─[3'UTR]─poly-A─3'
            ↑               ↑
          start            stop
          (M)           TAA/TAG/TGA
```

═══════════════════════════════════════════

**6 READING FRAME**

```
Çift sarmal:
5'─ATGCTAGCTAG─3'   ← (+) zincir
3'─TACGATCGATC─5'   ← (-) zincir

(+) Frame +1: ATG-CTA-GCT-AG
(+) Frame +2: TGC-TAG-CTA-G
(+) Frame +3: GCT-AGC-TAG

(-) Frame -1, -2, -3 (RC alıp aynı)

TOPLAM: 6 frame!
```

═══════════════════════════════════════════

**🧬 KODONLAR**

**Start:** ATG → M (Met)
**Stop:** TAA, TAG, TGA

**Alternatif Start (nadir):**

| Start | Organizma | Sıklık |
|-------|-----------|--------|
| ATG | Tüm | %85 |
| GTG | Bakteri | %10 |
| TTG | Bakteri | %3 |
| ATA | Mitokondri | Yaygın |

═══════════════════════════════════════════

**📏 ORF BOYUTLARI**

| Tip | AA | Örnek |
|-----|-----|-------|
| Mikropeptid | <50 | Düzenleyici |
| Küçük | 50-100 | İnsulin (51) |
| Orta | 100-500 | Çoğu enzim |
| Büyük | 500-1000 | DNA polimeraz |
| Dev | 1000+ | Titin (33,000!) |

İnsan ortalama: 375 AA

═══════════════════════════════════════════

**🔬 ORF ≠ GEN!**

ORF: ATG─...─STOP (matematiksel)
Gen: Promoter + 5'UTR + ORF + 3'UTR + korunmuşluk

**ORF gerçek mi diye doğrulamak:**
1. BLAST ile homolog ara
2. Pfam domain analizi
3. Codon Adaptation Index
4. Evrimsel korunmuşluk

═══════════════════════════════════════════

**💡 PRATİK SENARYOLAR**

**"Yeni protein arıyorum"**
1. Min 100 AA, ATG zorunlu, her iki zincir
2. En uzun ORF'leri al
3. Protein FASTA → BLAST'a yapıştır
4. Eşleşme yoksa → yeni protein!

**"mRNA → protein"**
1. mRNA FASTA yükle
2. Sadece (+) zincir
3. En uzun ORF = gerçek protein
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # KARŞILAŞTIRMA TABLOSU
    # ═══════════════════════════════════════════════════════════════════════

    "tum_tekrarlar_karsilastirma": {
        "category": "🧬 Tekrar Türleri",
        "title": "Tüm Türler — KARŞILAŞTIRMA",
        "icon": "📋",
        "content": """
**Tekrar Türleri Karşılaştırma Tablosu**

═══════════════════════════════════════════

**📊 GENEL TABLO**

| Tip | Boyut | Düzen | Renk |
|-----|-------|-------|------|
| SSR | 1-6 bp | Tandem | 🔴 |
| Mini | 10-100 bp | Tandem | 🟠 |
| LCR | Değişken | Düşük H | 🟣 |
| Inverted | Çift kol | RC | 🟢 |
| Palindrome | Bitişik | Self-RC | 🟡 |
| Dispersed | 50+ bp | Dağınık | 🟤 |
| Segmental | 1000+ bp | Dağınık | 🩷 |
| Interspersed | Motif | Bilinen | 🔵 |
| ORF | 50+ AA | Frame | 🩵 |

═══════════════════════════════════════════

**🆚 SIK KARIŞTIRILANLAR**

**1. SSR vs Minisatellit**

```
SSR:    (CA)10 → birim 2 bp
Mini:   (TTAGGG)100 → birim 6 bp

Fark: BİRİM BOYUTU
6 bp altı = SSR, üstü = Mini
```

**2. Inverted vs Palindrom**

```
Inverted:  ATCGAT─NNNN─CGAT   (spacer var)
Palindrom: GAATTC              (spacer yok)

Fark: SPACER. 0 = palindrom, 1+ = inverted
```

**3. Dispersed vs Segmental**

| | Dispersed | Segmental |
|--|-----------|-----------|
| Min uzunluk | 50 bp | 1000 bp |
| Min identity | %80 | %90 |
| Mesafe | 500 bp | 10.000 bp |
| Anlam | Gen aileleri | Hastalık |

**4. Tandem vs Interspersed**

```
Tandem:        ─CACACACA─       (yan yana)
Interspersed:  ─ATCG──ATCG──ATCG─ (dağınık, bilinen)
```

**5. LCR (Low COMPLEXITY) vs Low-COPY Repeat**

⚠️ AYNI KISALTMA, FARKLI ŞEY!

| | Low Complexity | Low-Copy |
|--|----------------|----------|
| Anlam | Düşük entropi | Az kopyalı |
| Sistemde | LCR sekmesi | Segmental |

**6. ORF vs Gen**

```
ORF: ATG─...─STOP    (sadece kodlayıcı)
GEN: Promoter + 5'UTR + ORF + 3'UTR + ...
```

═══════════════════════════════════════════

**🎯 NE ZAMAN HANGİSİ?**

| İhtiyaç | Tip |
|---------|-----|
| DNA parmak izi | SSR |
| Telomer ölçümü | Minisatellit |
| BLAST temizliği | LCR |
| Transpozon TIR | Inverted |
| RE bölgesi | Palindrome |
| Gen ailesi | Dispersed |
| Hastalık riski | Segmental |
| Genom anotasyon | Interspersed |
| Protein keşfi | ORF |
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # BLAST ALGORİTMA
    # ═══════════════════════════════════════════════════════════════════════

    "blast_seedextend": {
        "category": "🧮 Algoritma",
        "title": "BLAST & Seed-Extend",
        "icon": "🔬",
        "content": """
**BLAST (Basic Local Alignment Search Tool)**

Bilim tarihinin en çok atıf alan biyoinformatik aracı.

═══════════════════════════════════════════

**📜 TARİHÇE**

- 1990: Altschul, Gish, Miller, Myers, Lipman
- 100.000+ atıf
- 1997: Gapped BLAST + PSI-BLAST
- 2009: BLAST+ modern versiyon

═══════════════════════════════════════════

**🧮 ALGORİTMA — 3 AŞAMA**

**1️⃣ K-mer İndeksleme**
```
Sorgu: ATCGTTGCA
       └k=4: ATCG, TCGT, CGTT, ...

Hash:
  ATCG → [pozisyon 0]
  TCGT → [pozisyon 1]
```

**2️⃣ Tohum Bulma**
Aynı k-mer 2+ yerde varsa = TOHUM

**3️⃣ Uzatma**
```
Tohumdan iki yöne uzat:
  Sol uzatma:  ←──
  Sağ uzatma:  ──→

Mismatch eşiği aşılınca dur. Skoru kayıt et.
```

═══════════════════════════════════════════

**📊 BLAST AİLESİ**

| Tool | Sorgu | Veritabanı |
|------|-------|------------|
| blastn | DNA | DNA |
| blastp | Protein | Protein |
| blastx | DNA→Protein | Protein |
| megablast | DNA | DNA (yakın) |

═══════════════════════════════════════════

**📐 E-DEĞER**

```
E = K × m × n × e^(-λS)
Anlam: bu skoru tesadüfen elde etme sayısı
```

| E | Anlam |
|---|-------|
| <1e-100 | Mükemmel |
| 1e-50 | Çok güçlü |
| 1e-10 | Anlamlı |
| 1e-5 | Sınırda |
| >1 | Tesadüf |

**Kural:** E < 1e-5 → güvenilir homolog

═══════════════════════════════════════════

**🎯 BU UYGULAMADA**

Uygulama BLAST mantığını **taklit eder**:

```
Dispersed:
  K-mer: 12 (BLAST varsayılanı 11)
  Identity: %80
  Algoritma: Seed-Extend

Segmental:
  K-mer: 20 (megablast benzeri)
  Identity: %90
  Algoritma: Seed CHAINING (gelişmiş)
```

═══════════════════════════════════════════

**💡 DOĞRULAMA**

1. CSV ihraç et
2. İlginç bölgenin sequence'ını al
3. NCBI BLAST'a yapıştır
4. Aynı bölgeyi bulduysa → algoritma çalışıyor!
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # BİYOLOJİ TEMELLERİ
    # ═══════════════════════════════════════════════════════════════════════

    "biyoloji_temel": {
        "category": "🧬 Biyoloji",
        "title": "DNA, Gen, Genom Temelleri",
        "icon": "🌱",
        "content": """
**Biyolojinin Temel Kavramları**

═══════════════════════════════════════════

**🧬 DNA**

- Çift sarmal (Watson-Crick, 1953)
- 4 baz: A, T, G, C
- Şeker: Deoksiriboz

**Baz Eşleşmeleri:**
```
A ── T   (2 hidrojen bağı)
G ══ C   (3 hidrojen bağı)
```

═══════════════════════════════════════════

**🧬 RNA**

- Şeker: Riboz (DNA: deoksiriboz)
- Baz: U yerine T
- Genelde tek sarmal

| Tip | Görev |
|-----|-------|
| mRNA | Mesajcı |
| tRNA | AA taşıyıcı |
| rRNA | Ribozom yapısı |
| miRNA | Gen susturucu |

═══════════════════════════════════════════

**🧬 GEN — Memeli Yapısı**

```
[Promoter]─[5'UTR]─[Exon1]─[İntron]─[Exon2]─[3'UTR]─poly-A
└düzenleyici┘└mRNA┘└kodlayıcı┘└atılır┘└kodlayıcı┘└mRNA sonu┘
```

**Splicing:** İntronlar atılır → olgun mRNA

**Central Dogma:**
```
DNA → transkripsiyon → RNA → translasyon → PROTEİN
```

═══════════════════════════════════════════

**🧬 GENOM BOYUTLARI**

| Organizma | Boyut |
|-----------|-------|
| Virüs | 5K-200K bp |
| Bakteri | 1-10 milyon |
| Maya | 12 milyon |
| Drosophila | 175 milyon |
| **İnsan** | **3.2 milyar** |
| Lily | 60 milyar |

**İnsan:**
- 3.2 milyar bp
- 23 kromozom çifti
- ~20.000 gen
- %1.5 kodlayıcı, %50 tekrar
- Sıkıştırılmış 2 metre!

═══════════════════════════════════════════

**🧬 KROMOZOM**

DNA + histonlar = chromatin → kromozom

**Bölgeler:**
- **Telomer:** Uçlar (TTAGGG)n
- **Centromer:** Orta (alpha-satellite)
- **Heterokromatin:** Sıkı, az gen
- **Eukromatin:** Gevşek, gen-zengin

═══════════════════════════════════════════

**🧬 TRANSPOZON**

Genomda hareket eden DNA elementleri.

**Class I (RNA aracılı):**
- LINE: kendi RT
- SINE: LINE'ın RT'sini ödünç
- LTR: retroviral

**Class II (DNA aracılı):**
- TIR: cut & paste
- Helitron: rolling circle

```
Retrotransposon: DNA → RNA → cDNA → yeni yer (kopya kalır)
DNA Transpozon:  Pozisyon A → B (kopya kaybolur)
```

═══════════════════════════════════════════

**📚 EVRİM**

- **Homolog:** Ortak atadan
- **Ortolog:** Türler arası
- **Paralog:** Tür içi duplikasyon
- **Pseudogen:** Bozuk gen kopyası

═══════════════════════════════════════════

**💡 UYGULAMADAKİ KARŞILIKLAR**

| Konsept | Sistemde |
|---------|----------|
| Gen | ORF |
| Promoter | Interspersed (TATA) |
| İntron | LCR (AT-rich) |
| Telomer | Minisatellit (TTAGGG) |
| Centromer | Satellite kategori |
| Transpozon | Interspersed |
| Pseudogen | Dispersed (yüksek %) |
| Hastalık geni | Disease kategori |
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # SENARYO: ADLİ TIP
    # ═══════════════════════════════════════════════════════════════════════

    "senaryo_adli_tip": {
        "category": "💡 Pratik Senaryolar",
        "title": "Senaryo: Adli Tıp / DNA Parmak İzi",
        "icon": "🚨",
        "content": """
**Pratik Senaryo: DNA Parmak İzi**

⚠️ Eğitsel senaryo — gerçek adli tıp sertifikalı laboratuvar gerektirir.

═══════════════════════════════════════════

**📚 ARKA PLAN**

**STR (Short Tandem Repeat):**
- 2-7 bp birim, 5-50 kopya
- Adli tıp standardı

**CODIS (FBI):**
- 13 standart STR locus
- 1 trilyonda 1 yanılma payı

**Lokuslar:**

| Locus | Birim | Aralık |
|-------|-------|--------|
| TH01 | AATG | 4-13 |
| FGA | CTTT | 17-51 |
| D7S820 | GATA | 6-15 |
| vWA | TCTA | 11-21 |
| D13S317 | TATC | 7-15 |
| D18S51 | AGAA | 7-27 |
| D21S11 | TCTA | 24-38 |

═══════════════════════════════════════════

**🔬 ADIM ADIM**

**ADIM 1: DNA Yükle**
NCBI'den insan kromozom segmenti

**ADIM 2: Adli Tıp Parametreleri**
```
SSR Ara: ✓
  Min birim: 4
  Max birim: 5
  Min kopya: 5

Mismatch: %5
P-değer: 0.001
```

**ADIM 3: Filtreleme**
- Tür: SSR
- Birim: 4 (tetra-nükleotit)

**ADIM 4: Profil**

```
Locus       Allel 1    Allel 2
─────────────────────────────────
TH01        7          9
D13S317     11         12
D16S539     10         13
D18S51      14         16
```

═══════════════════════════════════════════

**🔬 KARŞILAŞTIRMA**

```
Örnek:        Şüpheli A:        Şüpheli B:
TH01: 7,9     TH01: 7,9 ✓      TH01: 8,10 ✗
                → Eşleşme        → Değil
```

13 lokus × ~1/100 = 1/10²⁶ → kesin eşleşme

═══════════════════════════════════════════

**⚠️ DİKKAT**

- Akrabalar yarı eşleşir
- Karışık örnek: 4+ allel
- Bozulmuş DNA: kısa STR'ler okunabilir

═══════════════════════════════════════════

**🎓 SUNUM**

> "DNA parmak izi 1984 — Sir Alec Jeffreys"
> "İlk vaka 1985 göçmen davası"
> "1987 Pitchfork — ilk DNA mahkumiyeti"
> "Modern CODIS 13 STR"
> "Ben örnek profil çıkardım, simülasyon yaptım"
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # SENARYO: HASTALIK TARAMA
    # ═══════════════════════════════════════════════════════════════════════

    "senaryo_hastalik_tarama": {
        "category": "💡 Pratik Senaryolar",
        "title": "Senaryo: Hastalık Geni Tarama",
        "icon": "🩺",
        "content": """
**Pratik Senaryo: Huntington Risk Tarama**

═══════════════════════════════════════════

**📚 HUNTİNGTON HASTALIĞI**

- Otozomal dominant
- HTT geni (4p16.3)
- Exon 1'de (CAG)n tekrarı

**Patolojik Eşik:**

```
Normal:     6-26 CAG
Risk:       27-35 (çocuğa geçer)
Hasta:      36-39 (geç başlangıç)
Çok hasta:  40+ (erken başlangıç)
Juvenil:    60+ (çocukluk)
```

═══════════════════════════════════════════

**🔬 ADIM ADIM**

**ADIM 1: HTT Yükle** (NM_002111, ~13 kb)

**ADIM 2: CAG Parametreleri**
```
SSR Ara: ✓
  Min birim: 3
  Max birim: 3
  Min kopya: 6
```

**ADIM 3: Filtreleme**
- Filtre: SSR
- Arama: CAG

**ADIM 4: Yorumlama**

```
(CAG)17 → NORMAL ✓
(CAG)42 → PATOLOJİK ⚠ → Doktora!
```

═══════════════════════════════════════════

**🩺 DİĞER HASTALIKLAR**

| Hastalık | Gen | Tekrar | Patolojik |
|----------|-----|--------|-----------|
| Huntington | HTT | (CAG)n | >36 |
| Frajil X | FMR1 | (CGG)n | >200 |
| Friedreich | FXN | (GAA)n | >70 |
| Myotonik | DMPK | (CTG)n | >50 |
| SCA1 | ATXN1 | (CAG)n | >41 |
| ALS C9orf72 | C9orf72 | (GGGGCC)n | >30 |

═══════════════════════════════════════════

**🔬 GENİŞ TARAMA**

*"Nörolojik hasta — hangi hastalık?"*

Sırayla:
1. (CAG)n → HTT, ATXN aileleri
2. (CGG)n → FMR1
3. (GAA)n → FXN
4. (CTG)n → DMPK
5. (GGGGCC)n → C9orf72

Her tekrar için min 30+ kopya.

═══════════════════════════════════════════

**📊 ÖRNEK RAPOR**

```
HASTA: XYZ
─────────────────────────
✓ HTT:    (CAG)17  NORMAL
✓ FMR1:   (CGG)23  NORMAL
⚠ ATXN1:  (CAG)42  PATOLOJİK
✓ DMPK:   (CTG)12  NORMAL

Klinik: SCA1 şüpheli.
Doktora yönlendirme.
```

═══════════════════════════════════════════

**⚠️ NOT**

Bu eğitsel — gerçek tanı için:
- Doktor değerlendirmesi
- Sertifikalı klinik lab
- PCR/sequencing doğrulama
- Genetik danışmanlık
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # SENARYO: EVRİM
    # ═══════════════════════════════════════════════════════════════════════

    "senaryo_evrim": {
        "category": "💡 Pratik Senaryolar",
        "title": "Senaryo: Evrimsel Analiz",
        "icon": "🌳",
        "content": """
**Pratik Senaryo: Bilinmeyen Türü Tanı**

═══════════════════════════════════════════

**📚 EVRİMSEL İMZALAR**

| Özellik | Memeli/İnsan |
|---------|--------------|
| GC içeriği | %38-42 |
| Kapsam | %40-60 |
| Alu | 1.1 milyon |
| LINE-1 | 500 bin |
| Genom | 1-3 Gb |

═══════════════════════════════════════════

**🔬 ADIM ADIM**

**ADIM 1: GC İçeriği**
```
%19 → Plasmodium
%32 → Mycoplasma
%38-45 → Memeli
%50 → E. coli
%72 → Streptomyces
```

**ADIM 2: Motif**
- Alu + LINE-1 → İNSAN/PRİMAT
- LTR → memeli/retroviral
- CRISPR → BAKTERİ/ARKEA

**ADIM 3: Kapsam**
```
%5 → bakteri/maya
%20-30 → Drosophila
%50 → memeli
%85 → bitki
```

**ADIM 4: ORF**
- Çok ORF + az tekrar → bakteri
- Az ORF + çok tekrar → memeli intergenik

═══════════════════════════════════════════

**🔬 SENARYO 1: TÜR TANIMA**

```
Bilinmeyen örnek:
GC: %42
Kapsam: %48
Alu: yüksek
LINE-1: yüksek

→ TANI: İNSAN DNA'SI
```

═══════════════════════════════════════════

**🔬 SENARYO 2: PSEUDOGEN**

*"Bu gen ailesinde kaç pseudogen?"*

1. Gen ailesi FASTA (~50 kb)
2. Dispersed: %70-95 identity
3. ORF analizi
4. Her kopyada ORF kontrol

```
Bölge 1: Tam ORF → FONKSİYONEL
Bölge 2: Premature stop → PSEUDOGEN
Bölge 3: Tam ORF → FONKSİYONEL
Bölge 4: Frameshift → PSEUDOGEN

→ 2 fonksiyonel, 2 pseudogen
```

═══════════════════════════════════════════

**🔬 SENARYO 3: GEN ÇOĞALMASI**

*"Yeni gen ailesi mi?"*

1. İlginç bölge yükle
2. Dispersed: Identity %70-90, Min 200 bp
3. Birden fazla kopya?
4. Her birinde tam ORF?

Pozitif:
```
5 kopya, 350-400 AA ORF her birinde
%80-95 identity
→ Fonksiyonel gen ailesi!
```

═══════════════════════════════════════════

**🔬 SENARYO 4: PALEO-DNA**

*"4000 yıllık örnek"*

- DNA bozulmuş, kısa parçalar
- Bakteri kontaminasyon olası
- LINE-1 hala tespit edilir

Analiz:
1. Min uzunluk 50 → 30
2. Mismatch %10 → %20
3. Modern insan ile karşılaştır

═══════════════════════════════════════════

**🔬 SENARYO 5: YATAY GEN TRANSFERİ**

*"Bakteriyel gen, eukaryotda nasıl?"*

Beklenen:
- GC komşu bölgelerden farklı
- İntron yok (bakteri tipi)
- Tipik bakteri codon kullanımı

Analiz:
1. Gen + flanking yükle
2. ORF tespit
3. GC: gen vs çevre
4. Farklıysa → potansiyel HGT

═══════════════════════════════════════════

**🌳 EVRİMSEL AKRABALIK**

| | DNA Benzerliği |
|--|----------------|
| İnsan-Şempanze | %98.8 |
| İnsan-Fare | %85 |
| İnsan-Maya | ortak %50 |
| İnsan-E.coli | <%50 ortak |
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # SENARYO: TP53 PROTEIN
    # ═══════════════════════════════════════════════════════════════════════

    "ornek_orf_analizi": {
        "category": "🩵 Protein Analizi",
        "title": "Senaryo: TP53 Protein Analizi",
        "icon": "🎬",
        "content": """
**Pratik Senaryo: TP53 Tümör Süpresörü**

═══════════════════════════════════════════

**🎯 GÖREV**
*"TP53 proteinini analiz et"*

═══════════════════════════════════════════

**ADIM 1: DNA Yükle**

NCBI: NM_000546 (TP53 mRNA, ~2.6 kb)

Beklenen:
- Uzunluk: ~2600 bp
- GC: ~%50

═══════════════════════════════════════════

**ADIM 2: ORF Tespit**

```
ATG zorunlu: ✓
Her iki zincir: ✓
Min AA: 50
```

Beklenen ORF:
- 393 AA
- Frame +1
- Konum ~200-1380 bp

═══════════════════════════════════════════

**ADIM 3: Protein Özellikleri**

```
TP53:
Uzunluk: 393 AA
MW: 43.653 Da (~44 kDa)
pI: 6.33 (asidik)
GRAVY: -0.756 (hidrofilik)
```

**Yorum:**
- 44 kDa → SDS-PAGE orta bant
- pI 6.33 → hücre içinde negatif yüklü
- GRAVY < 0 → çekirdek/sitozolik

═══════════════════════════════════════════

**ADIM 4: AA Kompozisyonu**

Beklenen yüksek değerler:
- **P %10+** → transactivation domain
- **S %10+** → fosforilasyon hedefleri
- **R %5+** → DNA bağlama bölgesi

═══════════════════════════════════════════

**ADIM 5: Domain Yapısı**

```
1───40─────102──────292──323───393
│   │      │        │   │     │
│TAD1│ TAD2 │  DBD  │OD│ Reg │
└────┘└─────┘└──────┘└──┘└────┘
 transaktiv.  DNA   olig  düzen.
              bağ.  omer.
```

- DBD'de %95 mutasyon
- Hotspot'lar: R175, R248, R273

═══════════════════════════════════════════

**ADIM 6: BLAST Doğrulama**

1. **🧪 Protein FASTA** dışa aktar
2. NCBI BLAST'a yapıştır
3. Beklenen:
   - Human p53: %100
   - Şempanze: %99
   - Fare: %85
   - Maya: yok (vertebrat-spesifik!)

═══════════════════════════════════════════

**ADIM 7: PDF Rapor**

Otomatik içerik:
- "TP53 393 AA tümör süpresörü..."
- ORF detayları
- AA grafiği
- Biyolojik yorum

═══════════════════════════════════════════

**🎓 SUNUM CÜMLELERİ**

✓ "393 AA tümör süpresörü"
✓ "pI 6.33 → asidik karakter"
✓ "Hidrofilik (GRAVY -0.76) → çözünür"
✓ "Yüksek prolin → transactivation"
✓ "Yüksek serin → fosforilasyon"
✓ "DNA bağlayıcı domain çekirdekte"
✓ "44 kDa Western blot ile doğrulanır"

═══════════════════════════════════════════

**📚 TP53 GERÇEKLERİ**

- "Genome guardian" lakabı
- Tüm kanserlerin %50'sinde mutant
- Apoptoz, hücre döngüsü, DNA tamiri
- 1979 SV40 ile keşif
- 1989 tümör süpresörü kanıtı
- 1993 "Year of the Molecule" (Science)
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # SENARYO: KLONLAMA
    # ═══════════════════════════════════════════════════════════════════════

    "senaryo_klonlama": {
        "category": "💡 Pratik Senaryolar",
        "title": "Senaryo: Moleküler Klonlama",
        "icon": "🧪",
        "content": """
**Pratik Senaryo: Geni Vektöre Takmak**

═══════════════════════════════════════════

**🎯 GÖREV**
*"GFP genini pUC19 plasmidine takmak"*

═══════════════════════════════════════════

**📚 KLONLAMA**

```
Vektör (pUC19):
─MCS────[geni buraya]────MCS─
└EcoRI─HindIII─BamHI─...─XhoI┘

İnsert (GFP):
EcoRI─[GFP]─HindIII

Adımlar:
1. Vektörü EcoRI + HindIII ile kes
2. GFP'yi de aynı enzimlerle kes
3. T4 ligase ile birleştir
4. E. coli'ye transforme
5. Antibiyotik (amp) ile seç
6. Mavi-beyaz seçim
```

═══════════════════════════════════════════

**🔬 UYGULAMA İLE**

**ADIM 1: pUC19 Yükle** (~2686 bp)

**ADIM 2: RE Tara**
```
Palindrom Ara: ✓
RE Bölgeleri: ✓
Min uzunluk: 4
Spacer: 0
```

**ADIM 3: Sonuçlar**

```
Konum   Enzim     Bölge
─────────────────────────
396     EcoRI     GAATTC
407     KpnI      GGTACC
414     SmaI      CCCGGG
421     BamHI     GGATCC
442     HindIII   AAGCTT
```

═══════════════════════════════════════════

**🎯 İYİ ENZİM SEÇİMİ**

İdeal enzim:
✓ Plasmidde TEK kez kesiyor (MCS)
✓ İnsert'te HİÇ kesmiyor
✓ Sticky end üretiyor
✓ Yüksek aktiviteli

KÖTÜ:
✗ 5 yerde kesen → çoklu kesim
✗ Genin içinde → gen bölünür

═══════════════════════════════════════════

**🧬 STİCKY vs BLUNT**

```
Sticky (EcoRI):
─G       AATTC─       ← yapışkan
─CTTAA       G─

Blunt (SmaI):
─CCC   GGG─           ← düz
─GGG   CCC─
```

Sticky → ligation %95 başarılı
Blunt → %30 başarılı (orientation yok)

═══════════════════════════════════════════

**🔬 ÇİFT KESİM**

İki farklı enzim → directional cloning

```
İnsert:    EcoRI─[GFP]─HindIII
Vektör:    ─EcoRI─...─HindIII─

Sadece DOĞRU yönde girer
```

═══════════════════════════════════════════

**💡 İPUCU**

**"MCS bul"**

1. Plasmidi yükle
2. RE tara
3. Birbirine YAKIN (50-100 bp) çoklu RE = MCS
4. Buradan enzim seç

═══════════════════════════════════════════

**🎓 SUNUM**

> "pUC19 analiz ettim, MCS'de 13 RE buldum"
> "EcoRI + HindIII çift kesim seçtim"
> "GFP'de bu enzimler kesmiyor"
> "Directional cloning ile yön kontrolü"
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # SENARYO: PRIMER
    # ═══════════════════════════════════════════════════════════════════════

    "senaryo_primer": {
        "category": "💡 Pratik Senaryolar",
        "title": "Senaryo: PCR Primer Tasarımı",
        "icon": "🧬",
        "content": """
**Pratik Senaryo: PCR Primer**

═══════════════════════════════════════════

**📚 PCR**

```
3 ADIM (her döngü):
1. Denaturation (95°C): DNA ayrılır
2. Annealing (50-65°C): Primer bağlanır
3. Extension (72°C): Polimeraz uzatır

30-40 döngü → 10⁹ kopya
```

═══════════════════════════════════════════

**🎯 İDEAL PRIMER**

| Özellik | İdeal |
|---------|-------|
| Uzunluk | 18-25 bp |
| GC | %40-60 |
| Tm | 55-65°C |
| 3' uç | G veya C |
| GC clamp | 3' uçta 1-3 GC |
| Hairpin | Yok |

═══════════════════════════════════════════

**🧮 Tm HESAP**

**Wallace (kısa):**
```
Tm = 2(A+T) + 4(G+C)
```

Örnek: ATCGATCGGGCC (12 bp)
- A+T=4, G+C=8
- Tm = 8 + 32 = 40°C ✗ DÜŞÜK

═══════════════════════════════════════════

**🔬 UYGULAMA İLE**

**ADIM 1: Hedef Yükle** (500 bp)

**ADIM 2: GC Kontrol**
- Memeli: %42 → primer da %42 civarı

**ADIM 3: LCR Bul**
```
Entropi sekmesi:
Pencere: 30 bp
Eşik: 1.5
```

**LCR'lerden UZAK** primer yerleştir!
LCR'lerde:
- Yanlış bağlanma
- Yüksek mutasyon

**ADIM 4: Palindrom Kontrol**

Primer içinde palindrom = hairpin = çalışmaz!

═══════════════════════════════════════════

**🎯 İYİ vs KÖTÜ**

🟢 İYİ:
```
5'─ATCGATCGAAGCTGGTAC─3'
   18 bp, %50 GC, Tm ~58°C
   3' uç: C (clamp)
```

🔴 KÖTÜ:
```
5'─AAAAAAAAAAAATGCAT─3'
   ↑ LCR (poly-A)

5'─GAATTCGAATTC─3'
   ↑ palindrom → hairpin
```

═══════════════════════════════════════════

**🧪 PRIMER ÇİFTİ**

✓ Forward (F): 5' uç
✓ Reverse (R): 3' uç (RC alınmış)
✓ Tm farkı < 5°C
✓ Birbirine bağlanmamalı

```
Hedef:    5'─[bölge]─3'
F:        5'─XXX           (sol)
R:               XXX─5'    (sağ, RC)
```

═══════════════════════════════════════════

**💡 AKIŞ**

1. Hedef yükle
2. Track View'da LCR + palindrom gör
3. Primer'ları LCR-uzak bölgelere
4. Tm hesapla
5. NCBI Primer-BLAST ile kontrol

═══════════════════════════════════════════

**🎓 SUNUM**

> "Hedefin LCR analizini yaptım"
> "Primer'larımı yüksek karmaşıklı bölgelere yerleştirdim"
> "Palindrom analizi ile hairpin riskini elimine ettim"
> "Tm hesabı ile annealing sıcaklığı belirlendi"
"""
    },

    # ═══════════════════════════════════════════════════════════════════════
    # SIK SORULAN SORULAR
    # ═══════════════════════════════════════════════════════════════════════

    "sik_sorular_genis": {
        "category": "💡 İpuçları",
        "title": "SSS — Sorun Giderme Detaylı",
        "icon": "❓",
        "content": """
**Sıkça Sorulan Sorular**

═══════════════════════════════════════════

**❓ Hiç sonuç bulamıyorum**

✓ FASTA gerçekten DNA mı? (RNA için U→T)
✓ Dosya çok kısa olabilir (<1 KB)
✓ Parametreler çok katı → varsayılana dön
✓ P-değer çok düşük → 0.05'e al
✓ Tüm tür kutuları işaretli mi?

═══════════════════════════════════════════

**❓ Çok fazla sonuç**

✓ P-değer düşür (0.05 → 0.01)
✓ Filtre kullan
✓ Min uzunluğu arttır
✓ Min kopya arttır
✓ Mismatch sıkılaştır (%10 → %5)

═══════════════════════════════════════════

**❓ Uygulama dondu mu?**

✓ Multi-thread aktif, BEKLE
✓ Görev Yöneticisi → Python CPU?
✓ %0 → gerçekten dondu, kapat
✓ %5+ → çalışıyor, sabırlı ol

═══════════════════════════════════════════

**❓ ORF gerçek mi?**

✓ ORF = potansiyel (kesin değil!)
✓ BLAST ile homolog ara
✓ Pfam domain analizi
✓ Min 100 AA kullan

═══════════════════════════════════════════

**❓ Dispersed vs Segmental?**

| | Dispersed | Segmental |
|--|-----------|-----------|
| Uzunluk | 50+ | 1.000+ |
| Kimlik | %80+ | %90+ |
| Mesafe | 500+ | 10.000+ |

═══════════════════════════════════════════

**❓ Motif dosyası nereden?**

✓ `motifs.json` → 160+ motif
✓ Dfam (dfam.org)
✓ Repbase (repeatmasker.org)
✓ JASPAR (TF motifleri)

═══════════════════════════════════════════

**❓ FASTA nereden?**

✓ NCBI: ncbi.nlm.nih.gov
✓ UCSC: genome.ucsc.edu
✓ Ensembl: ensembl.org
✓ Test: TP53 (~20 KB)

═══════════════════════════════════════════

**❓ pI hep ~7?**

✓ Çoğu sitozolik protein pI ~7
✓ D, E ve K, R dengelenirse 7
✓ Histon: pI ~10-12
✓ Pepsin: pI ~1-3

═══════════════════════════════════════════

**❓ Track View kalabalık**

✓ Sadece istediğin türleri aç
✓ P-değer sıkılaştır
✓ Min uzunluk arttır
✓ Bazı motif kategorisi kapat

═══════════════════════════════════════════

**❓ PDF açılmıyor**

✓ Adobe Reader veya Edge'de aç
✓ Dosya gerçekten kaydedildi mi?
✓ Disk dolu olabilir
✓ İzin sorunu olabilir

═══════════════════════════════════════════

**❓ Yardım sekmesinde konu bulamıyorum**

✓ Sol panelde 6 kategori var
✓ Her kategoride birden fazla konu
✓ Aşağı kaydır, hepsini gör
✓ ⓘ ikonlarına da bak (parametre yanı)
"""
    },
}
