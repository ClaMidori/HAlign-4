# HAlign4 ultralongo normal: HAlign4, FMAlign2 e MAFFT

Quatro organismos, quatro sequências por organismo, oito threads por ferramenta, três réplicas.

- `runs.csv`: 36 resultados efetivos, substituindo tentativas FMAlign2 apenas pelas respectivas réplicas repetidas.
- `all_attempts.csv`: preserva todas as execuções originais e retentativas, incluindo falhas.
- `summary.csv`, `tool_overview.csv`: médias e desvios-padrão de tempo, RSS e dois SP Scores, somente em execuções válidas.
- `compatibility_runs.csv` e `compatibility_summary.csv`: F1/Jaccard para HAlign4×FMAlign2, HAlign4×MAFFT e FMAlign2×MAFFT.
- `all_compatibility_attempts.csv`: histórico da concordância disponível ou indisponível.
- `source_snapshots`: CSV/JSON/logs/manifestos originais, sem arquivos FASTA alinhados.
- `archive_provenance.json`: hashes e método de fusão dos resultados.

O F1/Jaccard mede a concordância entre ferramentas, não a acurácia biológica. Um alinhamento não concluído não recebe score artificial. As quatro entradas são as mesmas das baterias anteriores; as bases ambíguas do E. coli foram normalizadas uniformemente para as três ferramentas.
