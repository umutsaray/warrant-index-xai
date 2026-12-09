# Faz 22 — v3 karşılaştırması

Her modelde 65 özellik, 50 replika, 12+12 sorgu. V3 mutlak WI5 sayıları (nokta/BH/BY): CoxPH 7/4/4, RSF 30/14/14, DeepSurv 0/0/0. Ölçekli WI5: 0/0/0, 4/1/0, 0/0/0. Ölçekli WI6: üçü de 0/0/0. B0/B1(K=10)/B2: CoxPH 33/5/5, RSF 32/2/0, DeepSurv 32/2/0.

Hücreler **yalnız WI / yalnız baseline** sayılarını verir.

| WI kümesi | Model | B1 K=10 | B2 | B-eş |
|---|---|---:|---:|---:|
| WI5 mutlak BH | CoxPH | 1/2 | 1/2 | 1/1 |
| WI5 mutlak BH | RSF | 14/2 | 14/0 | 14/14 |
| WI5 mutlak BH | DeepSurv | 0/2 | 0/0 | 0/0 |
| WI5 ölçekli nokta | CoxPH | 0/5 | 0/5 | 0/0 |
| WI5 ölçekli nokta | RSF | 4/2 | 4/0 | 4/1 |
| WI5 ölçekli nokta | DeepSurv | 0/2 | 0/0 | 0/0 |
| WI6 ölçekli nokta ve BH | CoxPH | 0/5 | 0/5 | 0/0 |
| WI6 ölçekli nokta ve BH | RSF | 0/2 | 0/0 | 0/0 |
| WI6 ölçekli nokta ve BH | DeepSurv | 0/2 | 0/0 | 0/0 |

Q_j=0: RSF WI5 mutlak noktada 1/30, BH ve BY'de 1/14; ölçekli noktada 1/4, BH'de 1/1. B1, B2 ve ilgili B-eş bu özelliği dışarıda bıraktı. Diğer model ve WI hücrelerinde 0.

Spearman (WI,m / WI6,m / WI,K10 / WI,R): CoxPH −0.171 / −0.579 / −0.098 / 1.000; RSF −0.519 / −0.366 / −0.433 / 0.993; DeepSurv −0.327 / −0.401 / −0.306 / 1.000.

Bağımsız saklı M_j eşleşmeleri: CoxPH 4, RSF 14, DeepSurv 0; en büyük mutlak fark 9.94e-17. N, WI6'da bağlayıcı olduğu satırlarda saklı WI6 ile eşleşti. Bütün v3 WI puanları ve nokta kararları yeniden üretildi; BH/BY saklı kararlardan okundu. V1 ikincil CSV: 27 özellik, CoxPH 153 TCGA sorgusu, RSF ve DeepSurv 12'şer TCGA sorgusu. V1 ölçekli WI5 için saklı ayrı karar tablosu kullanılmadı.

pytest: 211 geçti, 0 başarısız, 0 atlandı, 0 hata.
