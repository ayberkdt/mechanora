# Davranış değişiklikleri

Bu program sırasında **var olan** bir fonksiyonun verdiği sayı, kabul ettiği girdi ya da imzası değiştiğinde buraya yazılır. Yeni özellikler burada değil, [yetenek matrisindedir](CURRENT_CAPABILITY_MATRIX.md).

| Dilim | Nerede | Önce | Şimdi | Kimi etkiler |
|---|---|---|---|---|
| DY1 | `core.mass_properties.mass_properties` | ızgaraya özel toplam | elemanların kendi momentlerinden; aynı sayı, son basamaklar farklı olabilir (≤ 1e-14) | bit düzeyinde karşılaştırma yapanlar |
| DY1 | `CentreOfMass`, `InertiaComponent` | ağda reddedilirdi | ağda da çalışır | yok |
| DY3 | `fem.random_response.random_response`, YAML `random_vibration` | tabanla birlikte hareket eden sıra elemanların ataletinin bir kısmı yükte yoktu; etkin kütle payı serbest düğümlerin kütlesine bölünüyordu (F4) | bütün kütle | etkin kütle payı küçülür: konsolun ilk modunda, derinlikte 2, 4 ve 8 elemanla %1,7, %0,8 ve %0,4; ivme ve gerilme de az değişir |
| DY3 | `fem.base_motion.base_motion` | yalnız serbest düğümlerin kütle matrisini de kabul ederdi | bütün serbestlik derecelerinin kütlesini ister, yoksa `ValueError` | fonksiyonu elle çağıranlar: `Modal.whole_mass` verilmeli |
| DY3 | `fem.harmonic.HarmonicElasticity.base_load` | kendi toplamı | `Modal.whole_mass`; aynı sayılar | yok |
