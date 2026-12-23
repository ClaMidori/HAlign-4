# Auditoria de estrutura de gaps, identidade, SP e concordância entre alinhadores

**Dataset:** testes ultralongos `zenodo_3tools_20261222T125321`, snapshot final `snapshot_20261222T232429Z_after_ecoli_retry`.

**Origem dos resultados:** branch `release/ultralong`, commit do binário original `c34b34036fca40eae1f1e633f282091cfa3718e1`, repositório exportado em `a57cc73324366aa39bb2458863bd97c8e0b1cc54`. Quatro datasets (VARV, M_genitalium, S_pneumoniae, E_coli), três ferramentas (HAlign4, FMAlign2, MAFFT), três réplicas por combinação. 36/36 alinhamentos e 36/36 comparações entre pares de ferramentas com métricas válidas.

## Conteúdo

- `per_run_gap_identity_sp.csv`: 36 linhas, métricas por dataset, ferramenta e réplica, incluindo tempo e pico RSS.
- `per_run_pairwise_agreement.csv`: 36 linhas, F1, Jaccard, links compartilhados e exclusivos por par de ferramentas e réplica.
- `per_tool_summary.csv`: 12 linhas, médias dos indicadores de identidade nongap, gaps e SP, tempo e RSS.
- `pairwise_summary.csv`: 12 linhas, concordância nas duas direções, F1 e Jaccard por dataset e par de ferramentas.
- `audit_provenance.json`: hashes SHA-256 dos dois CSVs-fonte, modelo de pontuação, proveniência e limitações.
- `rebuild_gap_audit.py`: reproduz todos os CSVs e valida os resultados a partir dos arquivos originais no diretório pai.
- `BIOLOGICAL_INTERPRETATION.md`: hipóteses biológicas, limites inferenciais e próximos testes.

## Metodologia

Para cada MSA de quatro sequências, são considerados seis pares de sequências. Contagens por par-coluna:

- `pair_base_base_exact`: duas bases iguais alinhadas na mesma coluna;
- `pair_base_base_mismatch`: duas bases diferentes alinhadas na mesma coluna;
- `pair_base_gap`: base alinhada com gap na mesma coluna;
- `pair_double_gap`: gap-gap para determinado par de sequências.

**Atenção:** `pair_base_gap` não mede quantidade de eventos evolutivos, de posições únicas com gap, nem de segmentos de gap. Uma coluna do MSA pode produzir vários pares base-gap.

A **identidade nongap** é `pair_base_base_exact / (pair_base_base_exact + pair_base_base_mismatch)`. Não inclui base-gap no denominador; o contador de correspondências exatas pode incluir bases ambíguas. **Identidade estrita A/C/G/T permanece não medida**.

O **SP linear normalizado desta bateria** é `(exact - mismatch - base_gap) / (6 * msa_columns)`, com match +1, mismatch −1, base-gap −1 e gap-gap 0. Esta definição **não é intercambiável** com pontuadores históricos que usam outra penalidade de gap ou outro denominador.

A **concordância entre ferramentas** compara conjuntos de links entre posições originais dos resíduos, extraídos dos alinhamentos finais (F1, Jaccard). Essa métrica independe do número de colunas no MSA e, isoladamente, não valida a homologia biológica.

## Reproduzir / verificar

Dentro desta pasta no Jarvis:

```bash
python3 rebuild_gap_audit.py --check
```

Para reconstruir as saídas derivadas, sem tocar os CSVs originais:

```bash
python3 rebuild_gap_audit.py --write
python3 rebuild_gap_audit.py --check
```

## Política de armazenamento

Somente arquivos `.csv`, `.json`, `.md`, `.py`. Nenhum alinhamento final FASTA, MAF, HAL, PAF ou BAM foi incluído. Os CSVs históricos no diretório pai são apenas lidos, nunca reescritos.
