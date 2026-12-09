# Faz 22 ön kayıt

Yalnız saklı gerçek v3 çıktıları: model başına 65 özellik, 50 replika, 12+12 sorgu; CoxPH için v3 eşleşmiş tasarım. φ, açıklanan çıktı için TCGA atfı. Yeniden eğitim, bootstrap, açıklayıcı koşusu ve v1–v3/dondurulmuş dosya veya formül değişikliği yok. v3 7/4/4, 30/14/14, 0/0/0 ve M_j, N, WI_j yeniden üretilemezse dur. M_j farkını raporla.

Model başına m_rj = mean_x |φ_rjx|, m_j = mean_r m_rj. s_m v3 ölçekli analizinin medyan sıfır-olmayan |φ| ölçeği. K_j(top-K), m_rj sıralamasındaki ilk K'ye girilen replika oranı; K=5,10,20, birincil 10. SNR_j=mean_r(m_rj)/sd_r(m_rj). Eşitliklerde saklı panel sırası, sd için örneklem standart sapması; sıfır sd durumunda pozitif ortalama için +∞, 0/0 için tanımsız.

B0: m_j >= s_m. B1: B0 ve K_j >= 0.8 (üç K). B2: B0 ve SNR_j >= 3. B-eş: m_j sırasındaki ilk k; k modelin WI6 ölçekli BH sayısı, WI5 için ayrı olarak ilgili WI5 BH sayısı. WI kümeleri: WI5 mutlak dondurulmuş, WI5 ölçekli ve WI6 ölçekli (k=1, ρ=1); nokta, BH ve BY sayıları.

PHASE22_BASELINE_COUNTS.csv: model × kural. PHASE22_OVERLAP.csv: WI kümeleri ve birincil B1/B2/B-eş için kesişim, iki fark ve Jaccard. PHASE22_ONLY_WI.csv ve PHASE22_ONLY_BASELINE.csv: özellik, blok, m_j, üç K_j, SNR_j, F,S,U,G_claim,R,N, bağlayıcı bileşen ve blok içi M_j sırası; yalnız WI için karar gerekçesi. PHASE22_RANK_AGREEMENT.csv: Spearman(WI,m), (WI6,m), (WI,K), (WI,R). PHASE22_V1_REPLICA.csv: ikincil, 27 özellik, aynı kurallar, yalnız saklı veri varsa. PHASE22_REPORT.md: en çok bir sayfa, yalnız sayılar; iki yönlü farklar ve Q_j=0 sayıları/baseline dışlaması. Sonraki ekler ayrı ve post hoc etiketli. Yalnız PHASE22_* dosyaları, yerel commit, push yok, pytest raporlanır.
