
# primeiras tentativas (histórico)
# Brasil: LSTM vs. Árvore de Contexto
# TESTANDOOOOOO

setwd("C:/Users/Usuário/Desktop/UnB/TCC/TCC2 apoio")
source("funcoes_base.R")

# --- ler os genomas do Brasil e codificar ---
seqs_brasil <- ler_fasta("brazil_hpv16_complete_n23.fasta")
cod_brasil  <- lapply(seqs_brasil, codificar)

# treino/teste por genoma inteiro (não por posição!) 

set.seed(42)
n_genomas  <- length(cod_brasil)
idx_treino <- sort(sample(seq_len(n_genomas), 18))
idx_teste  <- setdiff(seq_len(n_genomas), idx_treino)

k <- 10
treino_brasil <- montar_janelas(cod_brasil[idx_treino], k)
teste_brasil  <- montar_janelas(cod_brasil[idx_teste], k)

cat("Janelas de treino:", nrow(treino_brasil$X), "| janelas de teste:", nrow(teste_brasil$X), "\n")


# ------------------------------------------------------------------------------
# 1 AQUI COMEÇA O TREINO E O TESSTE: LSTM original (k=10) -- valor que não sera utilizado no tcc

x_treino <- torch_tensor(treino_brasil$X + 1L, dtype = torch_long())
y_treino <- torch_tensor(treino_brasil$Y + 1L, dtype = torch_long())
x_teste  <- torch_tensor(teste_brasil$X + 1L, dtype = torch_long())
y_teste  <- torch_tensor(teste_brasil$Y + 1L, dtype = torch_long())

modelo <- modelo_lstm()
otimizador <- optim_adam(modelo$parameters, lr = 0.001)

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

modelo$eval()
saida_teste <- modelo(x_teste)
preditos <- as.numeric(saida_teste$argmax(dim = 2)) - 1L
reais <- as.numeric(y_teste) - 1L

cat("LSTM (k=10) - Acurácia:", round(mean(preditos == reais), 3),
    "| F1-Macro:", round(f1_macro(preditos, reais), 3), "\n")


# ------------------------------------------------------------------------------
# 3) Testando a nova função (com treino/teste) do algoritmo contexto, d=3 e c=1.5

d_max <- 3
C <- 1.5
n_total <- nrow(treino_brasil$X)
delta_n <- C * log(n_total)
k <- ncol(treino_brasil$X)

contagens3 <- vector("list", d_max + 1)
contagens3[[1]] <- table(treino_brasil$Y)  # contexto vazio
for (L in 1:d_max) {
  contextos <- apply(treino_brasil$X[, (k - L + 1):k, drop = FALSE], 1, paste, collapse = "")
  contagens3[[L + 1]] <- table(contextos, treino_brasil$Y)
}

preditos_arvore3 <- apply(teste_brasil$X, 1, prever_arvore_oficial,
                           contagens3 = contagens3, d_max = d_max, delta_n = delta_n, k = k)
reais_arvore3 <- teste_brasil$Y

cat("Árvore oficial (d=3, C=1,5) - Acurácia:", round(mean(preditos_arvore3 == reais_arvore3), 3),
    "| F1-Macro:", round(f1_macro(preditos_arvore3, reais_arvore3), 3), "\n")
