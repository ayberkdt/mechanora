# Var olan fonksiyonlarda değişenler

Planın kapsamında değişen imza, girdi ve sayılar. Yeni eklenenler burada değil, [AUDIT.md](AUDIT.md) içindedir.

| Dilim | Nerede | Değişen | Neden |
|:---|:---|:---|:---|
| [C01](../foundations/prereg/FD_C01_structure.md) | `fem.mesh.model.ElasticModel` | özel `_reduce(cases)` artık herkese açık `reduce(cases)`; yeni `unknowns`, `fingerprint`, `kind`, `grounded` | ortak sözleşme |
| C01 | `fem.modal_analysis.structural_model` | her `LinearStructure` nesnesini de alır; seçim olmayan koşulu açık hatayla reddeder | ortak sözleşme |
