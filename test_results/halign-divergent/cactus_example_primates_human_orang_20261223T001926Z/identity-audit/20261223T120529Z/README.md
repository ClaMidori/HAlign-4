## Auditoria de identidade HAlign4

Este diretório contém somente CSV/JSON. Arquivos FASTA, MAF, PAF ou HAL nunca são lidos nem copiados.

`identidade_nongap` = matches / (matches+mismatches), condicionada às posições efetivamente alinhadas. Inclui N↔N, se presentes.

`identidade_acgt_estrita` = AA+CC+GG+TT / total de pares A/C/G/T alinhados. Só calculável se o scorer armazenou contadores ACGT.

`fracao_colunas_gap` e `fracao_colunas_duplo_gap` explicam por que SP normalizado e identidade/concordância podem divergir.

F1 e Jaccard entre alinhadores não são métricas de identidade nucleotídica.

Arquivos históricos originais não são alterados.
