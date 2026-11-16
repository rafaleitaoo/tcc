# ============================================================
# LSTM pra prever a próxima base de DNA (HPV-16) - ponto de partida
#
# Ideia: em vez de eu te dar a árvore de contexto (como o Algoritmo
# Contexto faz), a LSTM tem que DESCOBRIR sozinha, só vendo as últimas
# k bases, qual costuma vir depois. É o mesmo tipo de tarefa que o
# João Pedro fez com insolação (prever o próximo valor a partir dos
# últimos), só que aqui a "próxima base" já é categórica (A/C/G/T),
# não precisa discretizar nada.
#
# Script novo, separado — não mexe nos scripts das árvores/matrizes.
# ============================================================

library(torch)

# --- 1. ler as sequências FASTA (Brasil, Europa, França) ---

ler_fasta <- function(caminho) {
  linhas <- readLines(caminho)
  inicios <- which(startsWith(linhas, ">"))
  fins <- c(inicios[-1] - 1, length(linhas))
  seqs <- mapply(function(i, f) paste(linhas[(i + 1):f], collapse = ""),
                  inicios, fins)
  unname(seqs)
}

seqs_brasil <- ler_fasta("brazil_hpv16_complete_n23.fasta")
seqs_europa <- ler_fasta("europe_sample_n23.fasta")
seqs_franca <- ler_fasta("franca_sample_n23.fasta")

# --- 2. mapear bases pra inteiros (mesma convenção de sempre: A=0,C=1,G=2,T=3) ---

mapa <- c(A = 0L, C = 1L, G = 2L, T = 3L)

codificar <- function(s) {
  chars <- strsplit(s, "")[[1]]
  chars <- chars[chars %in% names(mapa)]  # descarta N/R/Y/etc. (código IUPAC ambíguo)
  unname(mapa[chars])
}

cod_brasil <- lapply(seqs_brasil, codificar)
cod_europa <- lapply(seqs_europa, codificar)
cod_franca <- lapply(seqs_franca, codificar)

# --- 3. split treino/teste POR GENOMA INTEIRO (não por posição!) ---
# Isso é importante: os 23 genomas de um país são bem parecidos entre si.
# Se misturar posições de um mesmo genoma entre treino e teste, a LSTM
# "decora" em vez de aprender de verdade. Por isso o corte é genoma
# inteiro: alguns genomas completos só pro treino, outros só pro teste.

set.seed(2026)
n_genomas <- length(cod_brasil)  # 23 em cada país
idx_treino <- sort(sample(seq_len(n_genomas), 18))  # 18 treino, 5 teste
idx_teste  <- setdiff(seq_len(n_genomas), idx_treino)

# --- 4. montar o dataset de janela deslizante ---
# Ex.: k=10 -> usa as últimas 10 bases pra prever a base seguinte.
# (k=10 é só um ponto de partida; dá pra testar outros valores depois,
# inclusive k=3 pra comparar "cabeça a cabeça" com a árvore de contexto,
# que usa profundidade máxima d=3.)

montar_janelas <- function(lista_seqs, k) {
  X <- list(); Y <- integer(0)
  for (s in lista_seqs) {
    n <- length(s)
    if (n <= k) next
    idx_fim <- n - k
    for (i in seq_len(idx_fim)) {
      X[[length(X) + 1]] <- s[i:(i + k - 1)]
    }
    Y <- c(Y, s[(k + 1):n])
  }
  list(X = do.call(rbind, X), Y = Y)
}

k <- 10
treino_brasil <- montar_janelas(cod_brasil[idx_treino], k)
teste_brasil  <- montar_janelas(cod_brasil[idx_teste], k)

cat("Janelas de treino:", nrow(treino_brasil$X), "| janelas de teste:", nrow(teste_brasil$X), "\n")

# --- 5. tensores pro torch ---
# nn_embedding do torch espera índices começando em 1, não em 0 —
# por isso o "+1L" na hora de converter.

x_treino <- torch_tensor(treino_brasil$X + 1L, dtype = torch_long())
y_treino <- torch_tensor(treino_brasil$Y + 1L, dtype = torch_long())
x_teste  <- torch_tensor(teste_brasil$X + 1L, dtype = torch_long())
y_teste  <- torch_tensor(teste_brasil$Y + 1L, dtype = torch_long())

# --- 6. modelo: embedding -> LSTM -> camada linear -> 4 classes (A,C,G,T) ---

modelo_lstm <- nn_module(
  "ModeloDNA",
  initialize = function(vocab = 4, emb_dim = 8, hidden = 32) {
    self$emb  <- nn_embedding(vocab, emb_dim)
    self$lstm <- nn_lstm(emb_dim, hidden, batch_first = TRUE)
    self$fc   <- nn_linear(hidden, vocab)
  },
  forward = function(x) {
    out <- self$emb(x)
    out <- self$lstm(out)[[1]]        # saída em cada passo de tempo
    ultimo <- out[, dim(out)[2], ]    # fica só com o último passo
    self$fc(ultimo)
  }
)

modelo <- modelo_lstm()
otimizador <- optim_adam(modelo$parameters, lr = 0.001)

# --- 7. treino (poucas épocas pra começar, em lotes) ---

epocas <- 5
batch_size <- 256
n_treino <- x_treino$size(1)

for (ep in seq_len(epocas)) {
  perm <- as.integer(torch_randperm(n_treino)) + 1L
  perda_total <- 0
  n_lotes <- 0
  for (b in seq(1, n_treino, by = batch_size)) {
    idx <- perm[b:min(b + batch_size - 1, n_treino)]
    xb <- x_treino[idx, ]
    yb <- y_treino[idx]

    otimizador$zero_grad()
    saida <- modelo(xb)
    perda <- nnf_cross_entropy(saida, yb)
    perda$backward()
    otimizador$step()

    perda_total <- perda_total + perda$item()
    n_lotes <- n_lotes + 1
  }
  cat("Época", ep, "- perda média:", round(perda_total / n_lotes, 4), "\n")
}

# --- 8. avaliar no teste: acurácia e F1-macro ---

modelo$eval()
saida_teste <- modelo(x_teste)
preditos <- as.numeric(saida_teste$argmax(dim = 2)) - 1L  # volta pra 0..3 (A/C/G/T)
reais <- as.numeric(y_teste) - 1L

acuracia <- mean(preditos == reais)

f1_macro <- function(preditos, reais, classes = 0:3) {
  f1s <- sapply(classes, function(cl) {
    tp <- sum(preditos == cl & reais == cl)
    fp <- sum(preditos == cl & reais != cl)
    fn <- sum(preditos != cl & reais == cl)
    precisao <- if (tp + fp == 0) 0 else tp / (tp + fp)
    recall   <- if (tp + fn == 0) 0 else tp / (tp + fn)
    if (precisao + recall == 0) 0 else 2 * precisao * recall / (precisao + recall)
  })
  mean(f1s)
}

cat("\n--- Resultado LSTM (Brasil, k =", k, ") ---\n")
cat("Acurácia:", round(acuracia, 3), "\n")
cat("F1-Macro:", round(f1_macro(preditos, reais), 3), "\n")

# --- Próximo passo (ainda não incluído aqui de propósito) ---
# Comparar com uma árvore de contexto ajustada SÓ nos genomas de treino
# (cod_brasil[idx_treino], concatenados), usada pra prever os genomas
# de teste por máxima probabilidade dado o contexto mais longo que bater.
# Isso dá o "placar justo" LSTM vs. árvore de contexto, igual o João
# Pedro fez (COV vs. LSTM) — só que aqui e que a árvore vence ou não
# em acurácia/F1-Macro é a pergunta em aberto.
