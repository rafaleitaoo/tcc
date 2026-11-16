
# REDES X ALGORITMO - GERAL
# Brasil + Europa juntos

# o geral, qual método prevê melhor a próxima base do DNA — LSTM ou algoritmo?"

#  comparação justa, ou seja k=d
#  mesmo limiar --> delta n = C*log(n)
#  *** o n é a quantidade de bases em cada genoma (aprox 7.900), mas aqui utilizaremos
# o n como o do treino (7.900 x 320 que é aprox 2.528.000)

setwd("C:/Users/Usuário/Desktop/UnB/TCC/TCC2 apoio")
source("funcoes_base.R")

# ler os dois bancos e codificar os genomas (A/C/G/T -> 0/1/2/3) 
seqs_brasil <- ler_fasta("brazil_hpv16_complete_n23.fasta")   
seqs_europa <- ler_fasta("europe_all_n377.fasta")             

cod_brasil <- lapply(seqs_brasil, codificar)
cod_europa <- lapply(seqs_europa, codificar)

# juntar tudo no mesmo banco
cod_geral <- c(cod_brasil, cod_europa)
n_genomas <- length(cod_geral)
cat("Total de genomas juntando Brasil + Europa:", n_genomas, "\n")

# ------------------------------------------------------------------------------
# treino / teste --> 320 / 80

set.seed(42)
n_treino <- 320

idx_treino <- sort(sample(seq_len(n_genomas), n_treino))
idx_teste  <- setdiff(seq_len(n_genomas), idx_treino)

cat("Treino:", length(idx_treino), "| Teste:", length(idx_teste), "\n")


# 1 - FUNÇÃO REDE: treinar no treino, avaliar no teste, pra um dado k=d 

treinar_avaliar_lstm_geral <- function(k, epocas = 5, batch_size = 256) {
  treino_jan <- montar_janelas(cod_geral[idx_treino], k)
  teste_jan  <- montar_janelas(cod_geral[idx_teste], k)

  x_tr <- torch_tensor(treino_jan$X + 1L, dtype = torch_long())
  y_tr <- torch_tensor(treino_jan$Y + 1L, dtype = torch_long())
  x_te <- torch_tensor(teste_jan$X + 1L, dtype = torch_long())
  y_te <- torch_tensor(teste_jan$Y + 1L, dtype = torch_long())

  modelo <- modelo_lstm()
  otimizador <- optim_adam(modelo$parameters, lr = 0.001)
  n_tr <- x_tr$size(1)

  for (ep in seq_len(epocas)) {
    perm <- as.integer(torch_randperm(n_tr)) + 1L
    for (b in seq(1, n_tr, by = batch_size)) {
      idx <- perm[b:min(b + batch_size - 1, n_tr)]
      otimizador$zero_grad()
      saida <- modelo(x_tr[idx, ])
      perda <- nnf_cross_entropy(saida, y_tr[idx])
      perda$backward()
      otimizador$step()
    }
  }

  modelo$eval()
  saida_te <- modelo(x_te)
  preditos <- as.numeric(saida_te$argmax(dim = 2)) - 1L
  reais <- as.numeric(y_te) - 1L

  list(acuracia = mean(preditos == reais), f1 = f1_macro(preditos, reais))
}

# 1 - FUNÇAO ALGORITMO CONTEXTO

treinar_avaliar_arvore_geral <- function(d_max, C = 1.5) {
  treino_jan <- montar_janelas(cod_geral[idx_treino], d_max)
  teste_jan  <- montar_janelas(cod_geral[idx_teste], d_max)

  n_total <- nrow(treino_jan$X)
  delta_n <- C * log(n_total)
  k_loc <- ncol(treino_jan$X)

  contagens <- vector("list", d_max + 1)
  contagens[[1]] <- table(treino_jan$Y)
  for (L in 1:d_max) {
    contextos <- apply(treino_jan$X[, (k_loc - L + 1):k_loc, drop = FALSE], 1, paste, collapse = "")
    contagens[[L + 1]] <- table(contextos, treino_jan$Y)
  }

  preditos <- apply(teste_jan$X, 1, prever_arvore_oficial,
                     contagens3 = contagens, d_max = d_max, delta_n = delta_n, k = k_loc)
  reais <- teste_jan$Y

  list(acuracia = mean(preditos == reais), f1 = f1_macro(preditos, reais))
}

# ------------------------------------------------------------------------------
# 2 - rodando as funções com os 3 tetos

valores_k <- c(3, 6, 9)
resultados_geral <- data.frame()

for (kk in valores_k) {
  res_lstm <- treinar_avaliar_lstm_geral(kk)
  res_arvore <- treinar_avaliar_arvore_geral(kk)

  resultados_geral <- rbind(resultados_geral, data.frame(
    k_d = kk,
    metodo = c("LSTM", "Árvore"),
    acuracia = c(res_lstm$acuracia, res_arvore$acuracia),
    f1_macro = c(res_lstm$f1, res_arvore$f1)
  ))
  cat("k=d =", kk, "feito (Geral: Brasil + Europa, treino/teste real)\n")
}

print(resultados_geral)

# ------------------------------------------------------------------------------
# 3 - d=9: será que ele "trapaceia" por memorização?


d_check <- 9
treino_d9 <- montar_janelas(cod_geral[idx_treino], d_check)
teste_d9  <- montar_janelas(cod_geral[idx_teste], d_check)

contextos_treino <- unique(apply(treino_d9$X, 1, paste, collapse = ""))
contextos_teste   <- apply(teste_d9$X, 1, paste, collapse = "")

cobertura <- mean(contextos_teste %in% contextos_treino)
cat("Fração de contextos de teste (d=9) já vistos no treino (Geral):", round(cobertura, 3), "\n")
