# HAlign4 benchmark: V37_minipoa_iupac_multiref

7 datasets × 3 tentativas, 8 threads. Estes arquivos são métricas e provenance, **sem FASTAs alinhados**.

- `runs.csv`: métricas por execução, inclusive falhas e status.
- `summary.csv`: médias, desvio-padrão, SP completo e SP das consultas quando disponível.
- `comparison_with_main.csv`: comparação de ambas as versões.
- `source_snapshot/`: cópia de CSV/JSON dos benchmarks, sem FASTA.
- `archive_provenance.json`: origem e SHA-256 dos arquivos copiados.

**Compatibilidade F1/Jaccard não é inferível apenas dos SP scores.** Rode `--measure-compat` para medir links entre resíduos em reexecuções transitórias.
As saídas completas da main falham em quatro datasets, mas o diagnóstico adicional confirma consultas válidas.
