# Interpretação biológica dos gaps observados

## Questão principal

O HAlign4 apresenta identidade muito alta nos pares de bases que efetivamente alinha, mas, em S. pneumoniae e E. coli, tem maior fração de pares base–gap e SP normalizado menor do que FMAlign2/MAFFT. Isso é **compatível com uma hipótese de fragmentação ou falta de integração de homologias**, mas **não demonstra por si só que algum gap é biologicamente errado**.

**Gaps são marcadores do alinhamento, não mutações no FASTA original.** Podem representar indels reais, ausência de sequência ou incerteza. A sua posição pode alterar a correspondência entre nucleotídeos e, portanto, análises de conservação, indels, estimativa filogenética, seleção e anotação. Remover gaps indiscriminadamente pode gerar falsos matches e piorar a inferência biológica.

## Achados quantitativos (médias entre três réplicas, saída reprodutível)

### S. pneumoniae

- HAlign4: identidade nongap 99,070856%; SP linear normalizado 0,380748; 2.878.586 colunas; 4.122.966 pares base–gap (23,8715% dos pares-coluna); 10.901.649 links base-base.
- FMAlign2: identidade nongap 98,002249%; SP 0,677231; 2.443.628 colunas; 1.699.826 pares base–gap (11,5936% dos pares-coluna); 12.113.219 links base-base.
- Correspondências HAlign4 × FMAlign2: 10.856.414 compartilhadas; 45.235 exclusivas do HAlign4; 1.256.805 exclusivas do FMAlign2; 99,5851% dos links do HAlign4 estão no FMAlign2, e 89,6245% dos links do FMAlign2 estão no HAlign4; F1 0,943426; Jaccard 0,892911.

### E. coli

- HAlign4: identidade nongap 99,588081%; SP 0,580912; 5.644.298 colunas; 5.280.243 pares base–gap (15,5917% dos pares-coluna).
- FMAlign2: identidade nongap 99,151778%; SP 0,746169; 5.139.485 colunas; 2.896.051 pares base–gap (9,3915% dos pares-coluna).
- Correspondências HAlign4 × FMAlign2: 24.819.447 compartilhadas; 341.106 exclusivas do HAlign4; 1.533.202 exclusivas do FMAlign2; F1 0,963615; Jaccard 0,929785.

## Limitações: importante para não superinterpretar

1. Concordância entre dois programas, mesmo em 95% de F1, é um consenso algorítmico, não um padrão-ouro.
2. Identidade de bases só entre posições emparelhadas tem viés de seleção: não avalia as posições que a ferramenta decidiu deixar com gaps.
3. Um gap introduzido em um MSA não implica um indel evolutivo independente. Não interpretar os milhões de pares base-gap como milhões de mutações.
4. SP foi reconstruído com match +1, mismatch −1, base-gap −1 e gap-gap 0; outro esquema de scoring pode favorecer alinhamentos diferentes.
5. Valores nesta pasta correspondem ao modo ultralongo **normal**, não ao piloto divergente com Cactus.

## Próxima validação para determinar a significância biológica

- Executar comparações temporárias dos alinhamentos finais de HAlign4, FMAlign2 e MAFFT, com os mesmos FASTAs, preservando apenas resumos e coordenadas agregadas (sem armazenar os FASTAs alinhados).
- Localizar links base-base presentes no FMAlign2 e ausentes no HAlign4, por janela genômica; classificar fronteira de bloco, inserção/indel candidato, inversão, repetição e região ambígua.
- Medir o **comprimento e o número de segmentos contínuos de gaps** (gap openings, gap runs), não apenas pares base-gap. Isso distingue milhares de indels curtos de poucas lacunas longas.
- Comparar conservação de genes anotados, synteny e regiões de homologia confiável quando houver referência, além de simulações com alinhamento verdadeiro conhecido.
- Somente propor mudanças no algoritmo após isolar classes de discordância e validar regressões em datasets de controle.

## Referências científicas

- Redelings e Suchard. *Probabilistic Phylogenetic Inference with Insertions and Deletions* (2008): https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1000172
- *Insertions and Deletions: Computational Methods, Evolutionary Dynamics, and Biological Applications* (2024): https://pmc.ncbi.nlm.nih.gov/articles/PMC11385596/
- *Phylogenetic inference under varying proportions of indel-induced alignment gaps* (2009): https://pubmed.ncbi.nlm.nih.gov/19698168/
