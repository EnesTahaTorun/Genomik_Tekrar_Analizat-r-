"""
help_database.py
Bağlam-duyarlı yardım sistemi için merkezi bilgi tabanı.

İçerik:
  • TOOLTIPS: Parametreler için kısa anında ipuçları
  • TOPICS: Yardım sekmesi için detaylı konular
  • INTERPRETERS: Sonuçları yorumlamak için akıllı fonksiyonlar
"""

# ══════════════════════════════════════════════════════════════════════════
# TOOLTIP'LER — Parametrelerin yanındaki (i) ikonuna gelince çıkacak metinler
# ══════════════════════════════════════════════════════════════════════════

TOOLTIPS = {
    # ── SSR ─────────────────────────────────────────────────────────────────
    "ssr_main": (
        "🔴 SSR (Simple Sequence Repeat / Mikrosatellit)\n\n"
        "1-6 baz uzunluğunda kısa birim tekrarlarıdır.\n"
        "Örnek: (CA)n, (GAT)n, (CAGG)n\n\n"
        "Adli tıpta DNA parmak izi, bazı hastalıkların\n"
        "tanısında biyobelirteç olarak kullanılır."
    ),
    "ssr_min_unit": (
        "Birim uzunluğu MIN değeri (bp).\n"
        "1 = mononükleotit (AAAA...)\n"
        "2 = dinükleotit (CACACACA)\n"
        "3 = trinükleotit (CAGCAGCAG)"
    ),
    "ssr_max_unit": (
        "Birim uzunluğu MAX değeri (bp).\n"
        "1-6 arası standart SSR aralığıdır.\n"
        "Yüksek değer = daha çok arama, daha yavaş."
    ),
    "ssr_min_copies": (
        "Bir bölgenin SSR sayılması için tekrarın\n"
        "kaç kez ardışık olmasını istiyorsunuz?\n\n"
        "3 = tipik standart\n"
        "5+ = sadece çok belirgin SSR'ler"
    ),

    # ── Minisatellit ────────────────────────────────────────────────────────
    "mini_main": (
        "🟠 Minisatellit (VNTR)\n\n"
        "10-100 baz uzunluğunda birim tekrarlarıdır.\n"
        "Variable Number of Tandem Repeats olarak da bilinir.\n\n"
        "Klasik DNA parmak izi (Jeffreys yöntemi),\n"
        "telomer bölgeleri (TTAGGG)n bu kategoridedir."
    ),

    # ── LCR ─────────────────────────────────────────────────────────────────
    "lcr_main": (
        "🟣 LCR (Low Complexity Region)\n\n"
        "Düşük karmaşıklı bölgeler — Shannon entropisi\n"
        "kullanılarak tespit edilir.\n\n"
        "AAAAAAAA gibi tek bazdan oluşan bölgeler veya\n"
        "ATATATATAT gibi 2-bazlı tekrarlar buraya düşer.\n\n"
        "Protein agregasyonu (Alzheimer, Huntington)\n"
        "gibi hastalıklarla ilişkili olabilir."
    ),
    "lcr_window": (
        "Pencere boyutu (bp).\n\n"
        "Dizi bu boyutlu pencerelerle taranır.\n"
        "50 bp = standart, hassas\n"
        "100 bp = daha geniş bölgeler"
    ),
    "lcr_entropy": (
        "Shannon Entropi Eşiği (H).\n\n"
        "H = -Σ pᵢ log₂(pᵢ)   (i ∈ A,C,G,T)\n\n"
        "H = 0 → tek baz (AAAA...)\n"
        "H = 2 → maksimum çeşitlilik\n"
        "H < 1.5 → LCR (varsayılan eşik)"
    ),

    # ── Inverted ────────────────────────────────────────────────────────────
    "inv_main": (
        "🟢 Inverted Repeat (Ters Tekrar)\n\n"
        "Bir bölgenin ters-tamamlayıcısının yakınlarda\n"
        "tekrar etmesidir:\n\n"
        "  ATCG ----- CGAT\n"
        "  └─sol─┘    └─sağ─┘ (ATCG'nin RC'si)\n\n"
        "RNA saç tokası (hairpin) yapıları,\n"
        "transpozon TIR'ları, CRISPR bölgeleri\n"
        "bu yapılardandır."
    ),
    "inv_arm": (
        "Kol uzunluğu (bp).\n"
        "İki ters-tamamlayıcı bölgenin uzunluğu.\n\n"
        "6-30 bp = standart aralık"
    ),
    "inv_spacer": (
        "Spacer (Boşluk) uzunluğu (bp).\n"
        "İki kol arasındaki mesafe.\n\n"
        "0 = palindrom (tam bitişik)\n"
        "5-15 = stem-loop yapı"
    ),

    # ── Palindrome ──────────────────────────────────────────────────────────
    "pal_main": (
        "🟡 Palindrom\n\n"
        "Dizi kendi ters tamamlayıcısına eşit:\n"
        "  GAATTC → ters tamamlayıcı: GAATTC ✓\n\n"
        "Restriksiyon enzim tanıma bölgeleri\n"
        "(EcoRI, HindIII, BamHI...) buradan tanınır.\n\n"
        "DNA bağlanma proteinlerinin hedef\n"
        "bölgeleri sıklıkla palindromiktir."
    ),
    "pal_re": (
        "Restriksiyon Enzim Tanıma Bölgeleri.\n\n"
        "14 yaygın enzimin tanıma yerlerini\n"
        "otomatik olarak tarar:\n\n"
        "EcoRI, HindIII, BamHI, SalI, XhoI, NcoI,\n"
        "SmaI, KpnI, EcoRV, ClaI, NotI, PstI,\n"
        "SphI, XbaI"
    ),

    # ── Dispersed ───────────────────────────────────────────────────────────
    "disp_main": (
        "🟤 Dispersed Repeat (Dağınık Tekrar)\n\n"
        "Genomun farklı yerlerinde benzer\n"
        "(ama aynı olmayan) dizi blokları.\n\n"
        "BLAST benzeri 'Seed & Extend' algoritmasıyla\n"
        "bulunur:\n"
        "  1. K-mer tohumlar bulunur\n"
        "  2. Tohumdan iki yöne uzatılır\n"
        "  3. Mismatch eşiği aşınca durulur\n\n"
        "Gen ailelerinin evrimsel izlerini taşır."
    ),
    "disp_kmer": (
        "K-mer (tohum) uzunluğu.\n\n"
        "Daha küçük (8-10) = daha hassas, yavaş\n"
        "Daha büyük (15-20) = hızlı ama az bulgu\n"
        "12 = standart denge"
    ),
    "disp_identity": (
        "İki blok arasındaki minimum benzerlik %.\n\n"
        "%80 = orta benzerlik (varsayılan)\n"
        "%90 = çok yüksek benzerlik\n"
        "%70 = uzaktan akraba bloklar"
    ),
    "disp_distance": (
        "İki kopyanın arasındaki MIN mesafe (bp).\n\n"
        "Bu, tandem repeat'lerle Dispersed'ı\n"
        "ayırmak için. 500 bp altı tandem sayılır.\n\n"
        "Yüksek = sadece uzak kopyalar."
    ),

    # ── Segmental ───────────────────────────────────────────────────────────
    "seg_main": (
        "🩷 Segmental Duplikasyon\n\n"
        "Genomda 1.000 bp'den uzun, %90+ benzerlikli\n"
        "büyük blok kopyalanmalarıdır.\n\n"
        "İnsan genomunun ~%5'ini oluşturur.\n\n"
        "Hastalık ilişkileri:\n"
        "  • CMT1A (Charcot-Marie-Tooth)\n"
        "  • Williams sendromu\n"
        "  • Smith-Magenis sendromu\n\n"
        "Bu bölgelerdeki rekombinasyon hataları\n"
        "kromozom hastalıklarına yol açabilir."
    ),

    # ── ORF ─────────────────────────────────────────────────────────────────
    "orf_main": (
        "🩵 ORF (Open Reading Frame)\n\n"
        "Açık Okuma Çerçevesi — protein kodlama\n"
        "potansiyeli olan DNA bölgeleridir.\n\n"
        "Yapı:\n"
        "  ATG ........... STOP\n"
        "  (Met)          (TAA/TAG/TGA)\n\n"
        "Sistem 6 reading frame tarar:\n"
        "  3 forward (+1, +2, +3)\n"
        "  3 reverse (-1, -2, -3)"
    ),
    "orf_atg": (
        "ATG ile başlama zorunluluğu.\n\n"
        "✓ Açık → sadece ATG ile başlayan ORF'ler\n"
        "  (gerçek protein adayları)\n\n"
        "✗ Kapalı → her açık çerçeveyi göster\n"
        "  (kısmi ORF'ler dahil)"
    ),
    "orf_both": (
        "Her iki zinciri tara.\n\n"
        "✓ Açık → (+) ve (-) zincir analiz edilir\n"
        "  Toplam 6 reading frame\n\n"
        "✗ Kapalı → sadece (+) zincir\n"
        "  Sadece 3 reading frame (daha hızlı)"
    ),
    "orf_min_aa": (
        "Minimum protein uzunluğu (aminoasit).\n\n"
        "50 AA = standart eşik\n"
        "100 AA = sadece büyük proteinler\n"
        "30 AA = küçük peptidler dahil"
    ),

    # ── Genel ──────────────────────────────────────────────────────────────
    "mismatch": (
        "Uyumsuzluk (Hamming distance) eşiği.\n\n"
        "İki dizi karşılaştırılırken kabul\n"
        "edilebilir maksimum farklılık yüzdesi.\n\n"
        "%10 = standart, mutasyona toleranslı\n"
        "%5 = neredeyse tam eşleşme\n"
        "%20 = çok hoşgörülü"
    ),
    "p_value": (
        "İstatistiksel anlamlılık eşiği.\n\n"
        "Sadece P-değeri bu eşiğin altında olan\n"
        "tekrarlar raporlanır. Tesadüfi bulguları\n"
        "filtreler.\n\n"
        "0.05 = bilim standardı (5% yanılma payı)\n"
        "0.01 = daha katı (sadece çok güçlü kanıt)"
    ),
    "transposon": (
        "🔵 Transpozon (Interspersed Repeat)\n\n"
        "Genomda hareket eden DNA elementleri:\n\n"
        "• Alu — 1 milyon kopya (insan genomu %10)\n"
        "• LINE-1 — genom %17'si\n"
        "• HERV — eski retroviral kalıntılar\n"
        "• MIR, SINE, DNA transpozonlar...\n\n"
        "160+ motif veritabanından aranır."
    ),

    # ── Bilgi Çubuğu Kartları ──────────────────────────────────────────────
    "stat_seq_len": (
        "Toplam dizi uzunluğu (baz çifti).\n\n"
        "İnsan kromozomları ~50-250 milyon bp.\n"
        "Bakteri genomları 1-10 milyon bp.\n"
        "Virüs genomları 5-200 bin bp."
    ),
    "stat_gc": (
        "GC içeriği yüzdesi.\n\n"
        "İnsan: %41\n"
        "E. coli: %50.8\n"
        "Streptomyces: ~%72 (yüksek)\n"
        "Plasmodium: ~%19 (düşük)\n\n"
        "GC içeriği gen yoğunluğu, sıcaklık\n"
        "kararlılığı hakkında bilgi verir."
    ),
    "stat_coverage": (
        "Dizinin tekrarlarla kaplı yüzdesi.\n\n"
        "İnsan genomu: ~%50 tekrar\n"
        "E. coli: ~%5 tekrar\n"
        "Maize (mısır): ~%85 tekrar\n\n"
        "Yüksek kapsam → tekrar yoğun bölge"
    ),
    "stat_orf": (
        "Tespit edilen ORF (protein adayı) sayısı.\n\n"
        "Bir gen birden fazla ORF içerebilir.\n"
        "Her ORF tahmini bir proteindir."
    ),
    "stat_pi": (
        "pI = İzoelektrik Nokta\n\n"
        "Proteinin nötr yüklü olduğu pH.\n\n"
        "pI < 7 → asidik protein\n"
        "pI > 7 → bazik protein\n"
        "pI ≈ 7 → nötr protein\n\n"
        "Histon proteinleri pI ~10-12 (çok bazik)"
    ),
}


# ══════════════════════════════════════════════════════════════════════════
# TOPICS — Yardım sekmesindeki detaylı konular
# ══════════════════════════════════════════════════════════════════════════

TOPICS = {

    "kategori_baslama": {
        "category": "🚀 Başlangıç",
        "title": "Hoş Geldiniz!",
        "icon": "👋",
        "content": """
**Genomik Tekrar Analizörü Nedir?**

Bu uygulama DNA dizilerinizdeki tekrarlı bölgeleri, kodlanmış proteinleri ve özel motifleri otomatik olarak tespit eden modern bir biyoinformatik aracıdır.

**Ne Yapabilirsiniz?**

• 🔴 SSR ve Mikrosatellit tespiti
• 🟠 Minisatellit / VNTR analizi
• 🟣 Düşük karmaşıklı bölge (LCR) tespiti
• 🟢 Ters tekrarlar (Inverted Repeat)
• 🟡 Palindrom ve restriksiyon enzim bölgeleri
• 🟤 Dağınık tekrarlar (BLAST benzeri)
• 🩷 Segmental duplikasyonlar
• 🔵 160+ motif veritabanı (Alu, LINE, transpozonlar)
• 🩵 ORF tespiti, protein analizi, aminoasit kompozisyonu
• 📄 Profesyonel PDF rapor üretimi

**Hızlı Başlangıç:**

1. Sol panelden **FASTA Dosyası Yükle** butonuna basın
2. Test için: NCBI'den küçük bir gen indirin (örn: TP53, ~20 KB)
3. **Motif Listesi** olarak `motifs.json` yükleyin
4. **▶ ANALİZİ BAŞLAT** butonuna basın
5. Sonuçları sekmelerde inceleyin
6. **📄 PDF RAPOR OLUŞTUR** ile profesyonel rapor alın

**İpucu:** Her parametre kutusunun yanındaki **(i)** ikonuna fareyle gelirseniz hızlı açıklama görürsünüz!
"""
    },

    "ssr_detay": {
        "category": "🧬 Tekrar Türleri",
        "title": "SSR / Mikrosatellit Nedir?",
        "icon": "🔴",
        "content": """
**SSR (Simple Sequence Repeat)** veya **Mikrosatellit**

1-6 baz çifti uzunluğundaki kısa DNA birimlerinin yan yana tekrar etmesidir.

**Örnekler:**

• `(CA)10` = CACACACACACACACACACA  → di-nükleotit
• `(CAG)15` = CAGCAGCAGCAG... → tri-nükleotit
• `(GATA)8` = GATAGATAGATA... → tetra-nükleotit

**Biyolojik Önemi:**

🔬 **Adli Tıp** — DNA parmak izi profillemesinde her insanın kendine özgü SSR motifleri olduğu için kullanılır.

🏥 **Hastalıklar** — Bazı genetik hastalıklar SSR sayısının artmasıyla ilgilidir:
• Huntington hastalığı: (CAG)n genişlemesi
• Frajil X sendromu: (CGG)n genişlemesi
• Friedreich ataksisi: (GAA)n genişlemesi
• Myotonik distrofi: (CTG)n genişlemesi

🌱 **Bitki/Hayvan Genetiği** — Tür tanımlama, soy ağacı çıkarımı, ıslah programları

**Algoritmamız Ne Yapıyor?**

Sliding Window + Hamming Distance yöntemi kullanılır. Bir pencere alır, sonraki pencereyle karşılaştırır. Eğer fark %10'dan azsa "tekrar" sayar. Bu sayede mutasyon içeren tekrarları da yakalar.

**Parametre Tavsiyeleri:**

| Senaryo | Min Birim | Max Birim | Min Kopya |
|---------|-----------|-----------|-----------|
| Standart | 1 | 6 | 3 |
| Sadece güçlü SSR | 2 | 4 | 5 |
| Hastalık taraması | 3 | 3 | 8+ |
"""
    },

    "minisatellit_detay": {
        "category": "🧬 Tekrar Türleri",
        "title": "Minisatellit (VNTR) Nedir?",
        "icon": "🟠",
        "content": """
**Minisatellit** veya **VNTR (Variable Number of Tandem Repeats)**

10-100 baz çifti uzunluğunda, daha büyük birimlerin tekrar etmesidir.

**SSR'den Farkı:**

| Özellik | SSR | Minisatellit |
|---------|-----|--------------|
| Birim uzunluğu | 1-6 bp | 10-100 bp |
| Tipik tekrar sayısı | 5-50 | 5-100 |
| Bulunduğu yer | Tüm genom | Telomer/centromer yakını |

**Önemli Örnekler:**

🧬 **Telomer:** Kromozom uçlarında `(TTAGGG)n` tekrarı bulunur (insanda ~10-15 kb).

🧪 **Klasik DNA Parmak İzi:** Sir Alec Jeffreys 1984'te VNTR bölgelerini kullanarak ilk DNA parmak izi tekniğini geliştirdi.

🩸 **Hastalık:** D4S43 minisatellitinin alfa-globin geni içindeki varyasyonları sıtmaya direnç ile bağlantılıdır.

**Algoritma:** SSR ile aynı mantık, sadece pencere boyutu daha büyük (10-100 bp). Hız için bazı standart birim uzunlukları test edilir (10, 15, 20, 30, 50 bp).
"""
    },

    "lcr_detay": {
        "category": "🧬 Tekrar Türleri",
        "title": "LCR & Shannon Entropi",
        "icon": "🟣",
        "content": """
**LCR (Low Complexity Region) — Düşük Karmaşıklı Bölgeler**

DNA'nın bilgi yoğunluğu çok düşük olan bölgeleridir. Yani tek tip bazlardan oluşan veya çok az çeşitlilik gösteren diziler.

**Shannon Entropisi Nedir?**

Bilgi teorisinde bir dizinin "rastgelelik" miktarını ölçen formüldür:

```
H = -Σ pᵢ × log₂(pᵢ)        i ∈ {A, C, G, T}
```

Burada **pᵢ** her bazın dizide bulunma olasılığıdır.

**Yorumlama:**

| H Değeri | Anlamı | Örnek |
|----------|--------|-------|
| **0.0** | Tek tip baz | AAAAAAAAAA |
| **1.0** | İki baz | ATATATATATAT |
| **1.5** | LCR eşiği | (varsayılan eşik) |
| **2.0** | Maksimum çeşitlilik | ACGTACGTACGT |

**Neden Önemli?**

🧠 **Protein Hastalıkları:**
• Alzheimer ve Parkinson — beyinde protein agregatları LCR'lerden zenginleşir
• Huntington — Q (Glutamin) tekrarlı LCR'ler hastalık nedeni

🧬 **Yapısal:**
• Coiled-coil yapılar
• İntrinsik düzensiz bölgeler (IDR)
• Telomerik bölgeler

⚠️ **BLAST Filtresi:** BLAST araması yaparken LCR'ler genelde maskelenir, çünkü yanlış pozitif eşleşmelere sebep olur.

**Görselde Ne Görüyorsunuz?**

Entropi grafiğinde **kırmızı kesikli çizgi** H = 1.5 eşiğidir. Bu çizginin altında kalan kırmızı dolu bölgeler = LCR'lerdir.
"""
    },

    "inverted_detay": {
        "category": "🧬 Tekrar Türleri",
        "title": "Inverted Repeat (Ters Tekrar)",
        "icon": "🟢",
        "content": """
**Inverted Repeat (Ters Tekrar)**

Bir DNA bölgesinin **ters tamamlayıcısının** yakınlarda tekrar etmesidir.

**Yapısı:**

```
5'─ ATCGAT ── NNNNN ── ATCGAT ─3'
    └─sol─┘    └spacer┘   └─sağ─┘
```

Sağ kol, sol kolun ters tamamlayıcısıdır:
• ATCG → tamamlayıcısı TAGC → tersi CGAT

**Neden Önemli?**

🧬 **DNA İkincil Yapı (Saç Tokası / Hairpin):**

```
   ATCGAT
   ││││││  ← ters tamamlayıcı eşleşir
   TAGCTA
        \\      ← spacer döngü oluşturur
        loop
```

🦠 **Transpozonlar:** DNA transpozonların **TIR (Terminal Inverted Repeats)** uçlarındaki ters tekrarlardır. Transpozaz enzimi bu uçlardan tanır.

🔬 **CRISPR Bölgeleri:** CRISPR dizilerindeki direkt tekrarlar arasında ters tekrarlar bulunur.

🧪 **Promoter Bölgeleri:** Bazı transkripsiyon faktörleri palindromik (tam ters tekrar) bölgelere bağlanır.

**Parametre Anlamları:**

• **Min/Max Kol** — İki ters bölgenin uzunluğu (6-30 bp standart)
• **Max Spacer** — Aralarındaki maksimum boşluk (15 bp standart)
• **Mismatch Toleransı** — %15'e kadar uyumsuzluğa izin verilir

**Sıkça Karıştırılır:**

• **Inverted Repeat** = Spacer olabilir (boşluklu)
• **Palindrom** = Tam bitişik, spacer = 0
"""
    },

    "palindrom_detay": {
        "category": "🧬 Tekrar Türleri",
        "title": "Palindrom & Restriksiyon Enzimleri",
        "icon": "🟡",
        "content": """
**DNA Palindromu**

Bir dizi kendi ters tamamlayıcısına eşitse → palindromdur.

**Klasik Örnekler:**

```
GAATTC → ters tamamlayıcı: GAATTC ✓ (EcoRI)
AAGCTT → ters tamamlayıcı: AAGCTT ✓ (HindIII)
GGATCC → ters tamamlayıcı: GGATCC ✓ (BamHI)
```

**Türler:**

1️⃣ **Tam Palindrom (Spacer = 0):**
Restriksiyon enzimleri bunlara bağlanır

2️⃣ **Stem-Loop Palindrom (Spacer > 0):**
RNA saç tokası yapıları oluşturur

**Restriksiyon Enzimleri Nedir?**

Bakterilerin kendilerini virüslerden korumak için ürettikleri DNA-kesen enzimlerdir. Her enzim spesifik bir palindromik diziyi tanır ve keser.

**Sistemde Taranan 14 Yaygın Enzim:**

| Enzim | Tanıma Bölgesi | Kullanım |
|-------|----------------|----------|
| EcoRI | GAATTC | En yaygın klonlama |
| HindIII | AAGCTT | Klonlama |
| BamHI | GGATCC | Klonlama |
| SalI | GTCGAC | Klonlama |
| XhoI | CTCGAG | Klonlama |
| NcoI | CCATGG | Ekspresyon vektörleri |
| SmaI | CCCGGG | Blunt end klonlama |
| KpnI | GGTACC | Sticky end |
| EcoRV | GATATC | Blunt end |
| ClaI | ATCGAT | Klonlama |
| NotI | GCGGCCGC | 8-bp, nadir kesim |
| PstI | CTGCAG | Klonlama |
| SphI | GCATGC | Klonlama |
| XbaI | TCTAGA | Klonlama |

**Nerede Kullanılır?**

🧬 **Klonlama:** Genleri vektörlere takmak
🔬 **Restriksiyon Haritalama:** Genom organizasyonunu çıkarma
🩺 **Genetik Tanı:** SNP ve mutasyon tespiti
"""
    },

    "dispersed_detay": {
        "category": "🧬 Tekrar Türleri",
        "title": "Dispersed Repeat (BLAST benzeri)",
        "icon": "🟤",
        "content": """
**Dispersed Repeat (Dağınık Tekrar)**

Genomun farklı bölgelerinde benzer (ama tam aynı olmayan) DNA bloklarıdır.

**Tandem ile Farkı:**

```
TANDEM:  ABC ABC ABC ABC          (yan yana)
DISPERSED: ABC ........ABC........ABC  (uzakta)
```

**Algoritma: Seed & Extend (BLAST Mantığı)**

Bu, dünyanın en çok kullanılan biyoinformatik aracı **BLAST**'ın temel mantığıdır:

1️⃣ **K-mer İndeksleme:**
Tüm 12-baz kelimeler (örn) hash tablosuna konur.

2️⃣ **Tohum Bulma:**
Aynı kelime iki farklı yerde tekrar ediyorsa = TOHUM

3️⃣ **Uzatma:**
Tohumdan iki yöne uzatılır, mismatch oranı eşiği aşınca durulur.

**Parametre Etkileri:**

| Parametre | Düşük Değer | Yüksek Değer |
|-----------|-------------|---------------|
| K-mer | Hassas, yavaş | Hızlı, az hassas |
| Min Kimlik | Çok bulgu | Az ama kaliteli |
| Min Uzunluk | Kısa kopyalar | Uzun bloklar |
| Min Mesafe | Tandem'e yakın | Sadece uzak |

**Biyolojik Anlamı:**

🌳 **Gen Aileleri:** Globin genleri (HBA1, HBA2, HBB...) ortak atadan evrildi

🧬 **Pseudogen Tespiti:** İşlevsiz hale gelmiş gen kopyaları

📜 **Evrim:** Gen duplikasyon olaylarının izleri

**Track View'de:** Dispersed bulgular eşleşen partner bloklarıyla birlikte gösterilir, aralarına yarı saydam bir yay çizgisi çizilir.
"""
    },

    "segmental_detay": {
        "category": "🧬 Tekrar Türleri",
        "title": "Segmental Duplikasyon",
        "icon": "🩷",
        "content": """
**Segmental Duplikasyon (Low-Copy Repeat)**

Genomda **1.000 bp'den uzun**, **%90+ benzerlik** gösteren büyük blok kopyalanmalarıdır.

**Dispersed ile Farkı:**

| Özellik | Dispersed | Segmental |
|---------|-----------|-----------|
| Min uzunluk | 50 bp | **1.000 bp** |
| Min kimlik | %80 | **%90** |
| Min mesafe | 500 bp | **10.000 bp** |
| K-mer boyutu | 12 bp | **20 bp** |

**İnsan Genomunda:**

🧬 İnsan genomunun **~%5'i** segmental duplikasyondur.
🌍 Şempanze ile insan arasındaki en büyük genomik fark bunlardan kaynaklanır.

**Hastalık İlişkileri:**

🩺 **CMT1A (Charcot-Marie-Tooth Tip 1A):**
Kromozom 17p'deki 1.4 Mb'lık duplikasyon → periferal sinir hastalığı

🩺 **Williams Sendromu:**
Kromozom 7q11.23'teki delesyon → bilişsel ve kalp problemleri

🩺 **Smith-Magenis Sendromu:**
Kromozom 17p11.2 delesyon → gelişimsel gecikmeler

🩺 **DiGeorge Sendromu:**
Kromozom 22q11.2 delesyon → bağışıklık ve kalp anomalileri

**Niye Önemli?**

Bu bölgeler **rekombinasyon hatalarına yatkındır**. Mayoz sırasında yanlış eşleşme yapan duplikasyonlar büyük delesyon/duplikasyonlara yol açar → genetik hastalık.

**Algoritma: Seed Chaining**

Tek tek tohumlar yerine, aynı diagonalde yer alan ardışık tohumlar **zincirlenir**. Bu, küçük indeller ve mutasyonlara karşı dayanıklılığı arttırır.
"""
    },

    "interspersed_detay": {
        "category": "🧬 Tekrar Türleri",
        "title": "Interspersed Repeat & Transpozonlar",
        "icon": "🔵",
        "content": """
**Interspersed Repeat (Dağınık Tekrar Elementleri)**

Bilinen transpozon ve mobil element motiflerinin genom boyunca dağılmış kopyalarıdır.

**İnsan Genomunda Tekrar Dağılımı:**

```
Tüm genomun %50'si tekrarlardan oluşur:

  ████████████████  Alu (SINE)        ~%10  (1 milyon kopya!)
  ██████████████████████████  LINE-1   ~%17
  ██████████  LTR/HERV (eski virüsler) ~%8
  ██████  DNA transpozonlar             ~%3
  ████  Diğer (MIR, satellite)          ~%12
```

**Veritabanımız 160+ Motif İçeriyor:**

🟦 **SINE (Short Interspersed Elements):**
• Alu-Sx, Alu-Y, Alu-Yb8, Alu-Ya5
• MIR, MIRb, MIR3
• FLAM, FRAM, BC200

🟦 **LINE (Long Interspersed Elements):**
• LINE-1 (5'UTR, ORF1, ORF2)
• LINE-2, L1Hs, L1PA2, L1PA3
• CR1

🟦 **LTR (Endogenous Retroviruses):**
• HERV-K, HERV-H, HERV-W
• ERVL, MaLR, THE1A/B/C/D
• MLT1A0, MER41, MSTA

🟦 **DNA Transpozonlar:**
• Charlie, Tigger, Mariner
• hAT, PiggyBac, Helitron

🟦 **Satellite DNA:**
• Alpha-satellite (centromer)
• Beta-satellite, ALR, ACRO1
• HSAT2, HSAT3

🟦 **Telomerik:** TTAGGG tekrarı, subtelomerik

🟦 **Promoter Elementleri:**
• TATA box, CAAT box, GC box
• Sp1, AP1, AP2, NF-κB, p53, GATA

🟦 **CRISPR:** E. coli DR, Type I/II DR, PAM siteleri

🟦 **Hastalık Tekrarları:**
• Huntington (CAG), Frajil X (CGG)
• Friedreich (GAA), Myotonik (CTG)
• C9orf72 (GGGGCC) — ALS/FTD

**Motif Kategorileri Sekmesinde:**
İstediğiniz kategorileri açıp kapatabilirsiniz. Örneğin sadece SINE/LINE'ları aramak için diğer kategorileri kapatabilirsiniz.
"""
    },

    "orf_detay": {
        "category": "🩵 Protein Analizi",
        "title": "ORF (Open Reading Frame) Nedir?",
        "icon": "📖",
        "content": """
**ORF (Open Reading Frame) — Açık Okuma Çerçevesi**

DNA'da potansiyel olarak protein kodlayan bölgelerdir.

**ORF'nin Yapısı:**

```
5' ─ ATG ─ XXX ─ XXX ─ XXX ─ STOP ─ 3'
     │                       │
     Start kodonu        Stop kodonu
     (Methionine, M)     (TAA, TAG veya TGA)
```

**6 Reading Frame Nedir?**

DNA çift sarmalı olduğu için 6 farklı şekilde okunabilir:

```
DNA (+) zinciri:  A T G C T A G C T A G ...

Frame +1: ATG-CTA-GCT-AG    (1. baştan)
Frame +2: TGC-TAG-CTA-G     (2. başta başlar)
Frame +3: GCT-AGC-TAG       (3. başta başlar)

Reverse complement zinciri:
Frame -1, -2, -3 (aynı şekilde)
```

**Algoritmamız Ne Yapıyor?**

1. (+) zincir için 3 frame'i tara → ATG'den STOP'a kadar
2. (-) zincir için ters tamamlayıcı al, aynı şekilde tara
3. Her bulunan ORF'yi protein dizisine çevir
4. MW, pI, GRAVY, AA kompozisyonu hesapla

**Genetik Kod (Standart):**

```
ATG → M (Met)    Start kodonu
TAA → *           Stop (Ochre)
TAG → *           Stop (Amber)
TGA → *           Stop (Opal)

UCAGUC...        61 sense kodon → 20 AA
```

**Önemli Notlar:**

⚠️ Her ORF gerçek bir gen değildir! Sadece "potansiyel" protein kodlama gösterir.

✅ **ATG zorunluluğu** açık olduğunda daha güvenilir adaylar bulursunuz.

✅ **Min uzunluk 50 AA** standart eşiktir; daha kısa peptidler için 30 AA kullanılabilir.

🧬 **Promoter bölgeler** ATG'den önce gelir ve bu sistem onları aramaz — sadece kodlayıcı bölge taraması yapar.
"""
    },

    "protein_ozellikleri": {
        "category": "🩵 Protein Analizi",
        "title": "MW, pI, GRAVY Nedir?",
        "icon": "🧪",
        "content": """
**Protein Analizinde Hesaplanan 3 Temel Özellik**

═══════════════════════════════════════════

**1️⃣ MW (Molecular Weight) — Molekül Ağırlığı**

Proteinin Dalton (Da) cinsinden ağırlığıdır.

**Hesaplama:**
```
MW = Σ (her aminoasitin kütlesi) + 1 × H₂O
```

**Tipik Değerler:**

| Protein | MW |
|---------|-----|
| Insülin | 5.8 kDa |
| Albümin | 66 kDa |
| Hemoglobin | 64 kDa |
| Titin (en büyük insan proteini) | 3.800 kDa |

**Kullanımı:** SDS-PAGE jellerinde protein boyutu doğrulaması.

═══════════════════════════════════════════

**2️⃣ pI (Isoelectric Point) — İzoelektrik Nokta**

Proteinin **net yükünün sıfır olduğu pH değeridir**.

**Yorumlama:**

| pI | Tip | Örnek |
|----|-----|-------|
| < 5 | Çok asidik | Pepsin (pI 1) |
| 5-7 | Asidik | Albümin (pI 4.7) |
| 7-9 | Nötr | Çoğu enzim |
| 9-12 | Bazik | Histon (pI 10-12) |

**Kimyasal Mantık:**
Aminoasitlerin yan zincirleri pH'a göre yüklenir veya yüksüzleşir:
• **Asidik (D, E)** → düşük pH'ta nötr, yüksek pH'ta negatif
• **Bazik (K, R, H)** → düşük pH'ta pozitif, yüksek pH'ta nötr

pI = bunların dengelendiği noktadır.

**Kullanımı:**
🧪 **2D Jel Elektroforez** — proteinleri pI'ye göre ayırma
💊 **İlaç tasarımı** — fizyolojik pH'ta yük durumu önemlidir

**Hesaplama Yöntemi:**
Henderson-Hasselbalch denklemleri + bisection yöntemiyle iteratif olarak bulunur (pH 0-14 arasında).

═══════════════════════════════════════════

**3️⃣ GRAVY (Grand Average of Hydropathy)**

Proteinin **ortalama hidrofobikliğini** ölçer.

```
GRAVY = Σ (her AA'in hidropati skoru) / N
```

**Kyte-Doolittle Skalası:**

| AA | Skor | Tip |
|----|------|-----|
| I | +4.5 | Çok hidrofobik |
| V | +4.2 | Çok hidrofobik |
| L | +3.8 | Çok hidrofobik |
| F | +2.8 | Hidrofobik |
| ... | ... | ... |
| R | -4.5 | Çok hidrofilik |
| K | -3.9 | Çok hidrofilik |
| D | -3.5 | Çok hidrofilik |

**Yorumlama:**

✅ **GRAVY > 0** (pozitif) → Hidrofobik protein
   • Membran proteinleri, transporter'lar, reseptörler

✅ **GRAVY < 0** (negatif) → Hidrofilik protein
   • Sitoplazmik enzimler, çözünür proteinler, hormonlar

**Tipik Değerler:**

| Protein | GRAVY |
|---------|-------|
| Membran proteinleri | +0.5 ile +1.5 |
| Çözünür enzimler | -0.4 ile -0.1 |
| Hormonlar (insülin) | -0.3 |
| Histonlar | -0.6 |

**Kullanımı:**
🧬 **Lokalizasyon Tahmini** — protein hücrede nerede olabilir?
💊 **İlaç Tasarımı** — biyoyararlanım, çözünürlük tahminleri
🧪 **Saflaştırma** — hidrofobik/hidrofilik kromatografi seçimi
"""
    },

    "aminoasit_kompozisyon": {
        "category": "🩵 Protein Analizi",
        "title": "Aminoasit Kompozisyonu",
        "icon": "🌈",
        "content": """
**Aminoasit Kompozisyon Grafiği**

Bulunan proteinlerinizin hangi aminoasitlerden oluştuğunu gösterir. 20 standart aminoasit kimyasal sınıflarına göre renklendirilmiştir.

**Renk Kodları:**

🔵 **Açık Mavi — Hidrofobik (5 AA):**
• A (Alanin), V (Valin), L (Lösin), I (İzolösin), M (Metiyonin)
• Membran içi bölgelerde sık bulunur
• Su ile etkileşmez

🔷 **Koyu Mavi — Aromatik (3 AA):**
• F (Fenilalanin), W (Triptofan), Y (Tirozin)
• Halkalı yan zincirler
• UV-280 nm absorbansı buradan gelir

🟢 **Açık Yeşil — Polar (4 AA):**
• S (Serin), T (Treonin), N (Asparagin), Q (Glutamin)
• Hidrojen bağı yapar
• Hidroksil veya amid grupları

🟢 **Koyu Yeşil — Özel (3 AA):**
• C (Sistein) → disülfit köprüleri yapar
• G (Glisin) → en küçük AA, esneklik sağlar
• P (Prolin) → halkalı yapı, "kırılma noktası"

🩷 **Pembe — Negatif Yüklü (2 AA):**
• D (Aspartik asit), E (Glutamik asit)
• pH 7'de COO⁻ (negatif) yüklüdür

🔴 **Kırmızı — Pozitif Yüklü (3 AA):**
• K (Lizin), R (Arginin), H (Histidin)
• pH 7'de NH₃⁺ (pozitif) yüklüdür

**Yorumlama:**

🧪 **Hidrofobik Yüksek** → Membran proteini olabilir
🧪 **Pozitif Yüklü Yüksek** → DNA/RNA bağlayıcı (histon, ribozomal proteinler)
🧪 **Sistein Yüksek** → Disülfit köprülü, salgılanan protein
🧪 **Prolin Yüksek** → Kollajen, esnek bölgeler

**Ortalama İnsan Proteini Kompozisyonu:**

```
L: %10  K: %6   F: %4   W: %1
A: %7   E: %7   T: %6   M: %2
S: %8   D: %5   I: %4   C: %2
G: %7   R: %6   N: %4   Y: %3
V: %6   Q: %4   H: %3   P: %5
```

Sizin sonuçlarınızda bu oranlardan **çok sapma** varsa, özel bir protein türü buldunuz demektir!
"""
    },

    "gc_icerik": {
        "category": "📊 İstatistikler",
        "title": "GC İçeriği Ne Anlama Gelir?",
        "icon": "📊",
        "content": """
**GC İçeriği**

Dizinizin G+C bazlarının toplamının yüzdesidir.

```
GC% = (G_sayısı + C_sayısı) / Toplam Baz × 100
```

**Neden Önemli?**

🌡️ **Sıcaklık Kararlılığı:**
G≡C bağı 3 hidrojen bağıyla, A=T bağı 2 hidrojen bağıyla bağlanır. Bu yüzden GC zengin DNA daha kararlıdır (yüksek erime sıcaklığı).

🧬 **Gen Yoğunluğu:**
İnsan genomunda **GC zengin izokorlar** gen yoğunluğu yüksek bölgelerdir.

**Doğadaki Tipik GC İçerikleri:**

| Organizma | GC % | Not |
|-----------|------|-----|
| Plasmodium falciparum | %19 | Çok düşük (sıtma paraziti) |
| İnsan | %41 | Ortalama |
| Drosophila | %42 | Sirke sineği |
| C. elegans | %35 | Solucan |
| E. coli | %51 | Bakteri |
| Saccharomyces | %38 | Maya |
| Streptomyces | %72 | Çok yüksek (antibiyotik üreticisi) |
| Mycoplasma | %32 | Düşük (parazit) |

**Sizin Diziniz İçin Yorumlama:**

**< %35 (düşük):**
• AT zengin bir organizma (Plasmodium, bazı bakteriler)
• Telomer veya repetitif bölge olabilir
• İntronlar sıklıkla AT zengindir

**%35-55 (normal):**
• Memeli, böcek, omurgalı genom için tipik
• Karışık (intron + exon) bölge olabilir

**> %55 (yüksek):**
• Streptomyces, bazı bakteriler
• İnsan genomunda **CpG adası** olabilir → gen başlangıçları!
• Protein kodlayıcı bölgeler

**CpG Adaları:**

İnsan genomunda %60+ GC içerikli, 200+ bp uzunluğundaki bölgeler **CpG adaları** olarak adlandırılır. Bunlar genelde **gen promoter bölgeleridir** ve epigenetik olarak çok önemlidir (metilasyon).
"""
    },

    "kapsam_yuzde": {
        "category": "📊 İstatistikler",
        "title": "Kapsam (Coverage) Nedir?",
        "icon": "📐",
        "content": """
**Kapsam Yüzdesi**

Dizinizin ne kadarının tekrarlı bölgelerle kaplı olduğunu gösterir.

```
Kapsam % = (Tekrar bölgelerinin toplam uzunluğu / Dizi uzunluğu) × 100
```

⚠️ **Önemli:** Aynı bölgeyi birden fazla tekrar kaplasa bile **tek sayılır** — örtüşen bölgeler birleştirilir.

**Doğadaki Tipik Değerler:**

| Genom | Tekrar % | Kategori |
|-------|----------|----------|
| Maize (mısır) | ~%85 | Çok yüksek |
| Buğday | ~%80 | Yüksek |
| **İnsan** | **~%50** | Orta-yüksek |
| Şempanze | ~%50 | Orta-yüksek |
| Drosophila | ~%20 | Orta |
| C. elegans | ~%17 | Düşük |
| Maya | ~%5 | Çok düşük |
| **E. coli** | **~%5** | Çok düşük |

**Sizin Diziniz İçin:**

**< %10 (düşük):**
✓ Kodlayıcı yoğunluklu (cDNA, mRNA, tek gen)
✓ Bakteri genomu olabilir
✓ Çok az "junk" DNA

**%10-30 (orta):**
✓ Karışık genomik bölge
✓ Bazı introniler içerebilir
✓ Yarı kodlayıcı

**%30-60 (yüksek):**
✓ Tipik memeli genomik bölgesi
✓ İntron + intergenik mix
✓ Tipik insan kromozom segmenti

**> %60 (çok yüksek):**
✓ Centromer veya telomer yakını
✓ Heterokromatin bölgesi
✓ Bitki genomu olabilir
✓ Gen yoğunluğu çok düşük

**Önemli Not:**

Yüksek kapsam yüzdesi mutlaka "kötü" değildir! Tekrarlar:
• Genom organizasyonu sağlar (centromer, telomer)
• Düzenleyici bölgeler içerebilir
• Evrimsel yenilik kaynağıdır
"""
    },

    "track_view_kullanim": {
        "category": "📈 Görselleştirme",
        "title": "Track View Nasıl Okunur?",
        "icon": "🗺️",
        "content": """
**Genomik Track View — Nasıl Okunur?**

Bu görselleştirme **UCSC Genome Browser** tarzı standart genomik gösterimidir.

**Eksenler:**

➡️ **X ekseni (yatay):**
• Genomik pozisyon (baz çifti)
• 0'dan başlayıp dizi uzunluğuna kadar gider
• 1.0M = 1 milyon bp, 100k = 100 bin bp

⬆️ **Y ekseni (dikey):**
• Tekrar türleri (her satır farklı tür)
• Yukarıdan aşağıya: SSR → Mini → LCR → Inter → Inv → Pal → Disp → Seg → ORF

**Renkler ve Anlamları:**

🔴 **Kırmızı (SSR)** — Mikrosatellit konumları
🟠 **Turuncu (Minisatellit)** — VNTR konumları
🟣 **Mor (LCR)** — Düşük karmaşıklı bölgeler
🔵 **Mavi (Interspersed)** — Bilinen transpozonlar (Alu, LINE)
🟢 **Yeşil (Inverted)** — Ters tekrar yapıları
🟡 **Sarı (Palindrome)** — Palindromlar ve enzim bölgeleri
🟤 **Koyu Turuncu (Dispersed)** — Dağınık tekrarlar
🩷 **Pembe (Segmental)** — Büyük duplikasyonlar
🩵 **Cyan (ORF)** — Protein kodlayıcı bölgeler

**Özel Çizim: Yay Çizgileri**

🌉 Dispersed ve Segmental tekrarlarda iki nokta arasında **yarı saydam yay çizgisi** görürsünüz. Bu, kopya bloklarının genomda nerelerde eşleştiğini gösterir.

**Nasıl Yorumlanır?**

✅ **Bir bölgede çok renk kümelenmesi** → "Tekrar yoğun" bölge — büyük ihtimal heterochromatin

✅ **Cyan (ORF) sayısı az ve uzun** → Kodlayıcı bölge zayıf, intronik veya intergenik

✅ **Cyan'lar yoğun** → Gen-zengin bölge

✅ **Yay çizgileri çok** → Segmental duplikasyon noktası, hastalık riski yüksek

✅ **Mor (LCR) bantlar uzun** → AT/GC zengin tekrarlı bölge, BLAST'ta sorun çıkarır

**Pratik Tip:**

🔍 Track View'i PDF rapora dahil ederseniz, jüri/hocaya sunuş için harika bir görsel olur. Genomun tüm "manzarasını" tek karede gösterir.
"""
    },

    "entropi_grafik": {
        "category": "📈 Görselleştirme",
        "title": "Shannon Entropi Grafiği",
        "icon": "📈",
        "content": """
**Shannon Entropi Profili — Nasıl Okunur?**

Bu grafik dizinizin baz çeşitliliğini pencere bazında gösterir.

**Eksenler:**

➡️ **X ekseni:** Genomik pozisyon (bp)
⬆️ **Y ekseni:** Shannon Entropisi (H), 0-2 arasında

**Çizgi Türleri:**

🔵 **Mavi sürekli çizgi:** Her pencerenin entropi değeri
🔴 **Kırmızı kesikli çizgi:** LCR eşiği (varsayılan H = 1.5)
🔴 **Kırmızı dolu alanlar:** LCR olarak işaretlenen bölgeler

**Yorumlama:**

📈 **Çizgi yukarıda (H ≈ 2):**
✓ 4 baz da dengeli dağılmış
✓ Karmaşık, bilgi yoğun bölge
✓ Kodlayıcı genler genelde buradadır

📉 **Çizgi aşağıda (H < 1.5):**
✓ Tek tip baz baskın (örn: AAAAA, GGGGG)
✓ LCR (Düşük Karmaşıklı Bölge)
✓ Tekrar yoğun, BLAST'ta yanlış pozitif kaynağı

**Tipik Profiller:**

🟢 **Sağlıklı insan kodlayıcı bölge:**
```
H ≈ 1.85-1.95 sürekli
Az ama küçük dipler (intron sınırları)
```

🟡 **Centromer bölgesi:**
```
H ≈ 0.8-1.2 sürekli düşük
Alpha-satellite tekrarları
```

🔴 **Telomer bölgesi:**
```
H ≈ 1.0 (TTAGGG'nin entropisi)
Kromozom uçlarında
```

**Pencere Boyutu Etkisi:**

📏 **50 bp pencere (varsayılan):**
• Hassas, küçük LCR'leri yakalar
• Daha gürültülü grafik

📏 **100 bp pencere:**
• Daha pürüzsüz çizgi
• Sadece büyük LCR'leri görür

📏 **200 bp pencere:**
• Çok pürüzsüz
• Sadece çok büyük tekrarları gösterir

**Pratik İpucu:**

Bir gen analiz ediyorsanız ve grafikte uzun bir kırmızı bölge görüyorsanız, o bölgenin **gen olmadığından** emin olun! Promoter bölgeler bazen LCR olabilir ama kodlayıcı kısım genelde değildir.
"""
    },

    "z_score_pvalue": {
        "category": "📊 İstatistikler",
        "title": "Z-Skoru ve P-Değeri",
        "icon": "📐",
        "content": """
**İstatistiksel Anlamlılık — Bulgu mu, Tesadüf mü?**

Bulduğunuz tekrarın gerçekten anlamlı mı, yoksa rastgele bir tesadüf mü olduğunu hesaplar.

**Mantık:**

Eğer rastgele oluşturulmuş bir DNA dizisinde de bu tekrar bulunma olasılığı yüksekse → tesadüf
Eğer çok düşükse → gerçek biyolojik bulgu

**Z-Skoru Hesaplama:**

```
1. Birim olasılığı: p_unit = ∏ p(her bazın)
2. Beklenen sayı:   λ = N × p_unit^kopya_sayısı
3. Z-skoru:         Z = (1 - λ) / √λ
4. P-değeri:        P = 2 × Φ(-|Z|)
```

**Yorumlama:**

| Z-Skoru | P-Değeri | Anlam |
|---------|----------|-------|
| > 3 | < 0.001 | ⭐⭐⭐ Çok güçlü |
| 2-3 | 0.001-0.05 | ⭐⭐ Anlamlı |
| 1-2 | 0.05-0.32 | ⭐ Zayıf |
| < 1 | > 0.32 | ✗ Tesadüf olabilir |

**P-Değer Eşiği:**

🎯 **0.05 (varsayılan):**
✓ Bilim standardı
✓ %5 yanılma payı
✓ Çoğu makalede kabul edilir

🎯 **0.01:**
✓ Daha katı
✓ Sadece çok güçlü kanıt
✓ Klinik uygulamalar için tercih

🎯 **0.001:**
✓ Çok katı
✓ Genome-wide association çalışmaları
✓ Multiple testing düzeltmesi gerektiğinde

**Pratik Örnek:**

Diyelim ki 1.000.000 bp dizide (CA)10 tekrarı buldunuz.

- Rastgele DNA'da bu tekrarın çıkma olasılığı: ~10^-6
- Bu bir uzunlukta beklenen sayı: ~1
- Sizin bulduğunuz: 1
- → Z-skoru düşük, P-değer ~0.5 → tesadüf olabilir

Ama eğer 5 kez bulduysanız:
- Beklenen: 1, Gözlenen: 5
- → Z-skoru yüksek, P-değer çok düşük → biyolojik öneme sahip

**Hangi Türler Skorlanır?**

⚠️ Sadece **SSR ve Minisatellit** için P-değeri hesaplanır.
LCR, ORF, Inverted vb. için ayrı kriterler vardır (entropi, uzunluk).

**Filtreleme:**

P-değer eşiğini düşürürseniz daha az ama daha güvenilir sonuç alırsınız.
Yükseltirseniz daha fazla ama bazıları tesadüf olabilir.
"""
    },

    "uygulama_kullanimi": {
        "category": "🚀 Başlangıç",
        "title": "Uygulamayı Verimli Kullanma",
        "icon": "💡",
        "content": """
**Uygulamadan En İyi Şekilde Yararlanma**

═══════════════════════════════════════════

**🎯 1. Doğru Dosya Boyutu**

| Boyut | Süre | Önerilen |
|-------|------|----------|
| < 100 KB | 5-10 sn | Tek gen testi |
| 100 KB - 1 MB | 30-60 sn | Bakteri genomu, küçük gen kümesi |
| 1-5 MB | 1-3 dk | Bakteri kromozomu (E. coli ~4.6 MB) |
| 5-20 MB | 3-10 dk | İnsan küçük kromozomları |
| > 20 MB | Çok uzun | Önerilmez, böl ve fethet |

═══════════════════════════════════════════

**⚙️ 2. Parametre Ayarları**

**🟢 Hassas tarama (gen analizi):**
```
SSR: min=2, max=6, copy=3
LCR pencere: 30 bp
Mismatch: %5
P-değer: 0.01
```

**🟡 Standart tarama (varsayılan):**
```
SSR: min=1, max=3, copy=3
LCR pencere: 50 bp
Mismatch: %10
P-değer: 0.05
```

**🔴 Hızlı tarama (büyük dosya):**
```
SSR: min=2, max=4, copy=4
Minisatellit: kapalı
Dispersed: kapalı (en yavaş)
LCR pencere: 100 bp
```

═══════════════════════════════════════════

**🎨 3. Sekmeleri Etkili Kullanın**

📋 **Sonuçlar Tablosu:** Filtre + arama özellikleri var. "Filtre: SSR" yapıp sadece mikrosatellitleri inceleyebilirsiniz.

🗺️ **Track View:** Genel manzarayı görmek için en iyisi. Sunum için kullanın.

📈 **Entropi Profili:** LCR varlığını teyit etmek için. Kırmızı bölgeler = LCR.

🥧 **Tür Dağılımı:** Hangi tekrar türünün dominant olduğunu görmek için.

🧬 **Motif Kategorileri:** Sadece istediğiniz motif türlerini aktif/pasif yapın.

🩵 **Protein Analizi:** Bulunan ORF'leri tek tek inceleyebilirsiniz. En uzun proteinleri görmek için listeyi kullanın.

═══════════════════════════════════════════

**📄 4. PDF Rapor Faydalı Mıdır?**

Şu durumlarda **kesinlikle evet**:

✓ Hocaya/jüriye sunum için
✓ Makale eki olarak
✓ Sonuçları arşivlemek için
✓ Otomatik biyolojik yorumlar için
✓ Karşılaştırma yapmak için (farklı zamanlarda alınan raporlar)

═══════════════════════════════════════════

**💾 5. Dışa Aktarma Seçenekleri**

| Format | Ne İçin? |
|--------|----------|
| **CSV** | Excel'de açıp filtreleyebilir, kendi grafiğinizi çizebilirsiniz |
| **Protein FASTA** | BLAST'a yapıştırıp protein arama yapabilirsiniz |
| **PDF Rapor** | Hocaya sunum, dokümantasyon |

═══════════════════════════════════════════

**⚡ 6. Performans İpuçları**

🚀 **Yavaşsa ne yapmalı?**

1. Minisatellit'i kapatın (en yavaşlardan)
2. Dispersed kapatın
3. Min uzunlukları yükseltin (50 → 100 bp)
4. K-mer boyutunu büyütün (12 → 16)
5. Min mesafe ayarını artırın

🚀 **Multi-threading aktif!**

Sistem 4 CPU çekirdeği ile paralel çalışıyor. 7 farklı analiz türü aynı anda yapılır.
"""
    },

    "ipuclari": {
        "category": "💡 İpuçları",
        "title": "Sık Karşılaşılan Sorular",
        "icon": "❓",
        "content": """
**SSS — Sıkça Sorulan Sorular**

═══════════════════════════════════════════

**❓ Hiç sonuç bulamıyorum, neden?**

✓ FASTA dosyası gerçekten DNA mı? (RNA için U yerine T)
✓ Dosya çok kısa olabilir (< 1 KB güvenilir sonuç vermez)
✓ Parametreler çok katı olabilir — varsayılana dönün
✓ Tüm tür kutuları işaretli mi?

═══════════════════════════════════════════

**❓ Çok fazla sonuç çıkıyor, kalabalık.**

✓ P-değer eşiğini düşürün (0.05 → 0.01)
✓ Filtre kullanın (sadece SSR, sadece ORF gibi)
✓ Min uzunlukları arttırın
✓ Min kopya sayısını arttırın

═══════════════════════════════════════════

**❓ Uygulama donmuş gibi, tepki vermiyor.**

✓ Multi-thread aktif, arka planda çalışıyor
✓ Görev Yöneticisi'nde Python CPU kullanıyor mu?
✓ %0'sa gerçekten dondu, kapat ve baştan
✓ %5+ ise bekleyin, devam ediyor

═══════════════════════════════════════════

**❓ ORF buldum ama gerçek protein değil sanırım.**

✓ ORF = potansiyel protein (kesin değil!)
✓ Gerçek protein için BLAST yapın
✓ Protein FASTA dışa aktarıp NCBI'ye yapıştırın
✓ ATG zorunluluğunu açın

═══════════════════════════════════════════

**❓ "Dispersed" ile "Segmental" farkı ne?**

| | Dispersed | Segmental |
|--|-----------|-----------|
| Uzunluk | 50+ bp | 1.000+ bp |
| Kimlik | %80+ | %90+ |
| Mesafe | 500+ bp | 10.000+ bp |
| Önemi | Gen aileleri | Hastalık |

═══════════════════════════════════════════

**❓ Motif dosyası nereden indirebilirim?**

✓ `motifs.json` zaten 160+ motif içeriyor!
✓ Daha fazlası için: Dfam (dfam.org)
✓ Repbase (repeatmasker.org)
✓ JASPAR (transcription factors)

═══════════════════════════════════════════

**❓ FASTA dosyası nereden bulurum?**

✓ NCBI: ncbi.nlm.nih.gov → "Nucleotide" arama
✓ UCSC: genome.ucsc.edu → Table Browser
✓ Ensembl: ensembl.org → Export Data
✓ Hızlı test: TP53 geni (~20 KB)

═══════════════════════════════════════════

**❓ pI değeri hep ~7 çıkıyor, normal mi?**

✓ Çoğu sitozolik protein pI ~7 civarındadır
✓ Asidik (D, E) ve bazik (K, R) AA'lar dengelenirse 7 olur
✓ Histon proteinleri pI ~10-12 verir
✓ Pepsin gibi enzimler pI ~1-3 verir

═══════════════════════════════════════════

**❓ Track View görüntüsü çok kalabalık, nasıl temizlerim?**

✓ Sadece istediğiniz türleri açın (sol panel checkbox)
✓ P-değer filtresi sıkılaştırın
✓ Min uzunluk arttırın
✓ Belli kategori tipindeki motifleri kapatın
"""
    },
}


# ══════════════════════════════════════════════════════════════════════════
# AKILLI YORUMCULAR — Her grafik için sonuçlara göre özel açıklama
# ══════════════════════════════════════════════════════════════════════════

def interpret_track_view(summary: dict, seq_stats: dict) -> str:
    """Track View için bağlam-duyarlı yorumlar."""
    lines = ["**🔍 Sizin Sonuçlarınız İçin Yorum:**\n"]

    by_type = summary.get("by_type", {})
    coverage = summary.get("coverage_percent", 0)
    seq_len = seq_stats.get("length", 1)

    # Genel kapsam yorumu
    if coverage > 60:
        lines.append(
            f"📊 **Yüksek Tekrar Yoğunluğu:** Diziniz %{coverage} oranında "
            f"tekrarlarla kaplı. Bu, tipik bir memeli genomu özelliğidir "
            f"(~%50 beklenir). Heterochromatin veya centromer yakını bir "
            f"bölge olabilir.\n"
        )
    elif coverage > 30:
        lines.append(
            f"📊 **Orta Düzey Tekrar:** %{coverage} kapsamı, karışık "
            f"genomik bir bölgeyi (intron + intergenik) gösterir.\n"
        )
    elif coverage < 10:
        lines.append(
            f"📊 **Düşük Tekrar Yoğunluğu:** %{coverage} kapsam, "
            f"bunun bir gen-zengin veya kodlayıcı yoğunluklu bölge "
            f"olduğunu gösterir.\n"
        )

    # En sık bulunan tür
    if by_type:
        top_type = max(by_type.items(), key=lambda x: x[1])
        lines.append(
            f"🏆 **En Baskın Tekrar Türü:** {top_type[0]} ({top_type[1]} adet). "
        )
        if top_type[0] == "SSR":
            lines.append("Mikrosatellitler genom genelinde dağılmıştır.\n")
        elif top_type[0] == "Interspersed":
            lines.append("Transpozonlar baskın — tipik memeli genomu.\n")
        elif top_type[0] == "LCR":
            lines.append("Düşük karmaşıklıklı bölgeler bol — tekrarlı/intronik.\n")
        else:
            lines.append("\n")

    # Segmental duplikasyon uyarısı
    seg_count = by_type.get("Segmental", 0)
    if seg_count > 0:
        lines.append(
            f"⚠️ **Segmental Duplikasyon Tespit Edildi ({seg_count} adet):** "
            f"Bu bölgeler rekombinasyon hatalarına yatkındır. "
            f"Genetik hastalık riskli noktalar olabilir.\n"
        )

    # ORF yorumu
    orf_count = by_type.get("ORF", 0)
    if orf_count > 5:
        lines.append(
            f"🧬 **{orf_count} potansiyel protein bölgesi** bulundu. "
            f"Bu, dizinin gen-zengin olduğunu gösterir.\n"
        )

    return "\n".join(lines)


def interpret_entropy(summary: dict, seq_stats: dict) -> str:
    """Entropi profili için yorumlar."""
    lines = ["**🔍 Entropi Grafiği Analiziniz:**\n"]
    by_type = summary.get("by_type", {})
    lcr_count = by_type.get("LCR", 0)
    seq_len = seq_stats.get("length", 1)

    if lcr_count == 0:
        lines.append(
            "✅ **LCR Tespit Edilmedi:** Diziniz boyunca entropi değerleri "
            "yüksek seviyede kalmış. Bu, dizinin baz çeşitliliği açısından "
            "zengin olduğunu gösterir — kodlayıcı bölge için tipik.\n"
        )
    elif lcr_count < 5:
        lines.append(
            f"📍 **{lcr_count} adet LCR Bulundu:** Az sayıda düşük "
            f"karmaşıklı bölge var. Bunlar muhtemelen küçük tekrar "
            f"adacıkları veya poly-A kuyrukları.\n"
        )
    else:
        lines.append(
            f"⚠️ **{lcr_count} LCR Tespit Edildi:** Çok sayıda düşük "
            f"karmaşıklı bölge. BLAST araması yaparken bu bölgeleri "
            f"maskelemeniz önerilir, yanlış pozitif eşleşmelere "
            f"yol açabilirler.\n"
        )

    # Histogram analizi (pencere bazında)
    lines.append(
        "\n📈 **Grafiği Yorumlama:**\n\n"
        "• **Mavi çizgi yukarıda kalıyorsa** → diziniz baz çeşitliliği yüksek\n"
        "• **Çizgi sık sık kırmızı eşik altına düşüyorsa** → tekrarlı bölgeler\n"
        "• **Sürekli düşük H** → potansiyel centromer veya satellit DNA\n"
    )

    return "\n".join(lines)


def interpret_pie_chart(summary: dict) -> str:
    """Tür dağılım pasta grafiği için yorumlar."""
    lines = ["**🔍 Tür Dağılımınız Hakkında:**\n"]
    by_type = summary.get("by_type", {})
    total = sum(by_type.values()) or 1

    # Dominantı bul
    sorted_types = sorted(by_type.items(), key=lambda x: -x[1])
    if not sorted_types:
        return "Henüz veri yok."

    top1 = sorted_types[0]
    top1_pct = top1[1] / total * 100

    if top1_pct > 50:
        lines.append(
            f"🏆 **{top1[0]} %{top1_pct:.0f} ile baskın** "
            f"({top1[1]} / {total}). Bu kadar tek-türden ağırlıklı bir "
            f"dağılım, dizinin özel bir bölge olduğunu gösterir.\n"
        )

    # Çeşitlilik
    if len(sorted_types) >= 5:
        lines.append(
            f"🌈 **Çeşitlilik İyi:** {len(sorted_types)} farklı tekrar "
            f"türü tespit edildi. Diziniz biyolojik açıdan zengin "
            f"özelliklere sahip.\n"
        )

    # Spesifik yorumlar
    if "SSR" in by_type and by_type["SSR"] > 10:
        lines.append(
            "🧪 **SSR sayısı yüksek** — bu dizi DNA parmak izi veya "
            "popülasyon genetiği çalışmalarına uygun.\n"
        )

    if "Segmental" in by_type and by_type["Segmental"] > 0:
        lines.append(
            "⚠️ **Segmental Duplikasyon var** — hastalık-ilişkili "
            "rekombinasyon riskli bölgeler içeriyor.\n"
        )

    return "\n".join(lines)


def interpret_protein_stats(orf_summary: dict) -> str:
    """Protein istatistikleri için yorumlar."""
    if not orf_summary or orf_summary.get("count", 0) == 0:
        return "Henüz protein analizi yapılmadı."

    lines = ["**🔍 Proteinleriniz Hakkında Yorum:**\n"]

    avg_pi = orf_summary.get("avg_pI", 7)
    avg_gravy = orf_summary.get("avg_gravy", 0)
    count = orf_summary.get("count", 0)
    avg_aa = orf_summary.get("avg_aa", 0)

    # Sayı yorumu
    lines.append(
        f"📊 **Toplam {count} ORF tespit edildi**, ortalama uzunluk "
        f"{avg_aa} aminoasit.\n"
    )

    # pI yorumu
    if avg_pi < 5:
        lines.append(
            f"🧪 **Ortalama pI {avg_pi:.2f} (asidik):** Proteinleriniz "
            f"asidik karakterli. Bu, sitozolik enzimler veya sekresyon "
            f"proteinleri için tipiktir.\n"
        )
    elif avg_pi > 9:
        lines.append(
            f"🧪 **Ortalama pI {avg_pi:.2f} (bazik):** Bazik proteinler "
            f"baskın. Bu DNA/RNA bağlayıcı proteinler (histonlar, "
            f"ribozomal proteinler) için tipiktir.\n"
        )
    else:
        lines.append(
            f"🧪 **Ortalama pI {avg_pi:.2f} (nötr):** Proteinler nötr "
            f"karakterde — çoğu sitozolik enzim ve yapısal protein "
            f"bu aralıktadır.\n"
        )

    # GRAVY yorumu
    if avg_gravy > 0.3:
        lines.append(
            f"💧 **GRAVY skoru +{avg_gravy:.2f} (hidrofobik):** "
            f"Proteinleriniz **membran bölgeleri içeriyor olabilir**. "
            f"Transporter, reseptör veya membran enzimleri olabilir.\n"
        )
    elif avg_gravy < -0.3:
        lines.append(
            f"💧 **GRAVY skoru {avg_gravy:.2f} (hidrofilik):** "
            f"Proteinleriniz su-sevici, **çözünür proteinler**. "
            f"Sitozolik enzimler veya sekrete edilen proteinler "
            f"olabilir.\n"
        )
    else:
        lines.append(
            f"💧 **GRAVY skoru {avg_gravy:+.2f} (dengeli):** "
            f"Proteinler ne çok hidrofobik ne çok hidrofilik. "
            f"Globüler proteinler için tipik.\n"
        )

    return "\n".join(lines)


def interpret_category_chart(summary: dict) -> str:
    """Motif kategori dağılımı yorumları."""
    by_cat = summary.get("by_category", {})
    if not by_cat:
        return "Henüz motif eşleşmesi yok. Motif dosyası yükleyip analizi tekrar başlatın."

    lines = ["**🔍 Motif Dağılımınız:**\n"]
    sorted_cats = sorted(by_cat.items(), key=lambda x: -x[1])
    total = sum(by_cat.values())

    top_cat = sorted_cats[0]
    lines.append(
        f"🏆 **En Baskın Kategori:** {top_cat[0]} ({top_cat[1]} eşleşme, "
        f"%{top_cat[1]/total*100:.1f}).\n"
    )

    # Spesifik yorumlar
    if top_cat[0] == "SINE":
        lines.append(
            "🧬 SINE elementleri (özellikle Alu) memeli genomlarının "
            "%10'unu oluşturur. Bu beklenen bir bulgudur.\n"
        )
    elif top_cat[0] == "LINE":
        lines.append(
            "🧬 LINE-1 elementleri insan genomunun en zengin "
            "transpozon ailesidir (~%17). Bu beklenen bir bulgudur.\n"
        )
    elif top_cat[0] == "Disease":
        lines.append(
            "⚠️ **Hastalık Motifi Ağırlıklı!** Diziniz Huntington, "
            "Frajil X gibi hastalıklarla ilişkili tekrar bölgelerini "
            "içeriyor.\n"
        )
    elif top_cat[0] == "Promoter":
        lines.append(
            "🧬 Promoter elementleri baskın — diziniz gen düzenleyici "
            "bölgeler içeriyor (TATA, GC box vb.).\n"
        )
    elif top_cat[0] == "Endonuclease":
        lines.append(
            "🧪 Restriksiyon enzim bölgeleri yoğun — diziniz "
            "klonlama için uygun.\n"
        )

    if "CRISPR" in by_cat and by_cat["CRISPR"] > 0:
        lines.append(
            f"🦠 **CRISPR bölgesi tespit edildi!** Bakteriyel "
            f"savunma sistemi izleri içeriyor.\n"
        )

    return "\n".join(lines)
