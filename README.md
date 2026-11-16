# TCC — Inferência em Cadeias de Ordem Variável (COV) com Aplicações em DNA

Repositório com os códigos em R utilizados no Trabalho de Conclusão de Curso (Estatística, UnB), sobre estimação de árvores de contexto via Algoritmo Contexto (Rissanen, 1983) e comparação com uma rede neural recorrente (LSTM), aplicados a genomas de HPV-16 do Brasil, Europa e França.

Este repositório contém apenas o código. Os dados (sequências FASTA do NCBI Virus, arquivos de resultado intermediários) não estão incluídos aqui.

## Estrutura

### `01-arvores-contexto/`
Implementação e aplicação do Algoritmo Contexto a cada grupo geográfico, e as matrizes de transição estimadas a partir das árvores.

- `arvore_contexto_brasil.R`, `arvore_contexto_europa.R`, `arvore_contexto_franca.R` — estimação da árvore de contexto (uma por genoma) em cada grupo.
- `matrizes_transicao.R` — cálculo das matrizes de transição médias por país.
- `visualizar_matrizes.R` — visualização das matrizes já calculadas.
- `comparacao_arvores_paises.R` — comparação das árvores estimadas entre Brasil, Europa e França.

### `02-lstm-vs-arvore/`
Comparação entre a LSTM e o Algoritmo Contexto, com o mesmo `k = d` (janela da LSTM = profundidade máxima da árvore) em cada rodada, para que nenhum dos dois métodos tenha acesso a mais informação que o outro.

- `funcoes_base.R` — funções compartilhadas pelos scripts de comparação (leitura de FASTA, codificação, etc.).
- `lstm_dna_exploratorio.R` — primeira implementação da LSTM para prever a próxima base do DNA.
- `comparacao_final_brasil.R`, `comparacao_final_europa.R`, `comparacao_final_franca.R` — comparação LSTM x Árvore de Contexto, por grupo geográfico.
- `comparacao_final_geral.R` — comparação geral (Brasil + Europa, agrupados), sem distinção geográfica.

### `03-dados-coleta-ncbi/`
Scripts para consultar, via NCBI E-utilities, a data de coleta (`collection_date`) das sequências usadas.

- `datas_coleta_brasil_europa_amostra.R` — amostras de 23 sequências (Brasil e Europa).
- `datas_coleta_franca.R` — amostra de 23 sequências da França.
- `datas_coleta_europa_completa.R` — população completa da Europa (377 sequências).

### `04-rascunhos/`
Versões anteriores, exploratórias, mantidas aqui por transparência/reprodutibilidade, mas substituídas pelas versões finais acima.

- `rascunho_lstm_primeiras_tentativas.R`
- `rascunho_redes_neurais_brasil.R`
- `rascunho_redes_neurais_inicial.R`

## Fonte dos dados

Genomas completos de HPV-16, filtrados por região geográfica (Brasil, Europa, França), obtidos via NCBI Virus / NCBI E-utilities.
