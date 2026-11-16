# AI FINAL - BRASIL

# COMPARAÇÃO FINAL — LSTM vs. Árvore de Contexto, Brasil


setwd("C:/Users/Usuário/Desktop/UnB/TCC/TCC2 apoio")
source("funcoes_base.R")

seqs_brasil <- ler_fasta("brazil_hpv16_complete_n23.fasta")
cod_brasil  <- lapply(seqs_brasil, codificar)

# treino/teste por genoma inteiro — mesmo do rascunho
set.seed(42)
n_genomas  <- length(cod_brasil)
idx_treino <- sort(sample(seq_len(n_genomas), 18))
idx_teste  <- setdiff(seq_len(n_genomas), idx_treino)

# dentro do treino, reserva pra validação (não toca nos 5 de teste) 
set.seed(42)
idx_treino_sub <- sort(sample(idx_treino, 14))
idx_val        <- setdiff(idx_treino, idx_treino_sub)

cat("Treino:", length(idx_treino_sub), "| Validação:", length(idx_val), "\n")

# ------------------------------------------------------------------------------
# 1 treinar e avaliar cada método num dado k=d

treinar_avaliar_lstm <- function(k, epocas = 5, batch_size = 256) {
  treino_jan <- montar_janelas(cod_brasil[idx_treino_sub], k)
  val_jan    <- montar_janelas(cod_brasil[idx_val], k)

  x_tr <- torch_tensor(treino_jan$X + 1L, dtype = torch_long())
  y_tr <- torch_tensor(treino_jan$Y + 1L, dtype = torch_long())
  x_va <- torch_tensor(val_jan$X + 1L, dtype = torch_long())
  y_va <- torch_tensor(val_jan$Y + 1L, dtype = torch_long())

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
  saida_val <- modelo(x_va)
  preditos <- as.numeric(saida_val$argmax(dim = 2)) - 1L
  reais <- as.numeric(y_va) - 1L

  list(acuracia = mean(preditos == reais), f1 = f1_macro(preditos, reais))
}

# AQUI TEM O MESMO C=1.5, MAS O DELTA N MUDA! 
# ele depende do log(n), e na priemira parte, o n era só de uma base (7.900), 
# já nessa parte, o n é a junção de todas as bases utilizadas no treino (7.900x14)
# e foi utilizado 14 porque separei 4 pra ser um "pre teste" dos 3 valores de 3,6 e 9
# pra não ter roubo no teste final

treinar_avaliar_arvore <- function(d_max, C = 1.5) {
  treino_jan <- montar_janelas(cod_brasil[idx_treino_sub], d_max)
  val_jan    <- montar_janelas(cod_brasil[idx_val], d_max)

  n_total <- nrow(treino_jan$X)
  delta_n <- C * log(n_total)
  k_loc <- ncol(treino_jan$X)

  contagens <- vector("list", d_max + 1)
  contagens[[1]] <- table(treino_jan$Y)
  for (L in 1:d_max) {
    contextos <- apply(treino_jan$X[, (k_loc - L + 1):k_loc, drop = FALSE], 1, paste, collapse = "")
    contagens[[L + 1]] <- table(contextos, treino_jan$Y)
  }

  preditos <- apply(val_jan$X, 1, prever_arvore_oficial,
                     contagens3 = contagens, d_max = d_max, delta_n = delta_n, k = k_loc)
  reais <- val_jan$Y

  list(acuracia = mean(preditos == reais), f1 = f1_macro(preditos, reais))
}

# ------------------------------------------------------------
# 2) Sweep: mesmo k=d (3, 6, 9) pros dois métodos, só na validação
# ------------------------------------------------------------

valores_k <- c(3, 6, 9)
resultados_sweep <- data.frame()

for (kk in valores_k) {
  res_lstm <- treinar_avaliar_lstm(kk)
  res_arvore <- treinar_avaliar_arvore(kk)

  resultados_sweep <- rbind(resultados_sweep, data.frame(
    k_d = kk,
    metodo = c("LSTM", "Árvore"),
    acuracia = c(res_lstm$acuracia, res_arvore$acuracia),
    f1_macro = c(res_lstm$f1, res_arvore$f1)
  ))
  cat("k=d =", kk, "feito\n")
}

print(resultados_sweep)

# ------------------------------------------------------------
# 3) Diagnóstico do d=9: ele "trapaceia" por memorização?
#    (checa quantos contextos de 9 bases da validação já
#    apareceram, idênticos, no treino)
# ------------------------------------------------------------

d_check <- 9
treino_d9 <- montar_janelas(cod_brasil[idx_treino_sub], d_check)
val_d9    <- montar_janelas(cod_brasil[idx_val], d_check)

contextos_treino <- unique(apply(treino_d9$X, 1, paste, collapse = ""))
contextos_val    <- apply(val_d9$X, 1, paste, collapse = "")

cobertura <- mean(contextos_val %in% contextos_treino)
cat("Fração de contextos de validação (d=9) já vistos no treino:", round(cobertura, 3), "\n")
# resultado obtido: 0,996 -> confirma que d=9 é quase memorização pura
# (genomas do Brasil são muito parecidos entre si). Por isso NÃO usamos
# d=9 como resultado final, e sim d=6.

# ------------------------------------------------------------
# 4) Avaliação final no conjunto de TESTE real, com k = d = 6
#    (valor escolhido a partir do sweep acima)
#    >>> ESTE BLOCO AINDA NÃO FOI RODADO -- é o passo que faltava
#        pra fechar a comparação direito. <<<
# ------------------------------------------------------------

k_final <- 6
treino_final <- montar_janelas(cod_brasil[idx_treino], k_final)
teste_final  <- montar_janelas(cod_brasil[idx_teste],  k_final)

# --- LSTM, k=6, treino completo (18 genomas) / teste real (5 genomas) ---
x_tr <- torch_tensor(treino_final$X + 1L, dtype = torch_long())
y_tr <- torch_tensor(treino_final$Y + 1L, dtype = torch_long())
x_te <- torch_tensor(teste_final$X + 1L, dtype = torch_long())
y_te <- torch_tensor(teste_final$Y + 1L, dtype = torch_long())

modelo_final <- modelo_lstm()
otimizador_final <- optim_adam(modelo_final$parameters, lr = 0.001)
n_tr <- x_tr$size(1)

for (ep in seq_len(5)) {
  perm <- as.integer(torch_randperm(n_tr)) + 1L
  for (b in seq(1, n_tr, by = 256)) {
    idx <- perm[b:min(b + 256 - 1, n_tr)]
    otimizador_final$zero_grad()
    saida <- modelo_final(x_tr[idx, ])
    perda <- nnf_cross_entropy(saida, y_tr[idx])
    perda$backward()
    otimizador_final$step()
  }
}

modelo_final$eval()
saida_te <- modelo_final(x_te)
preditos_lstm_final <- as.numeric(saida_te$argmax(dim = 2)) - 1L
reais_final <- as.numeric(y_te) - 1L

cat("LSTM (k=6, teste real) - Acurácia:", round(mean(preditos_lstm_final == reais_final), 3),
    "| F1-Macro:", round(f1_macro(preditos_lstm_final, reais_final), 3), "\n")

# --- Árvore de contexto, d=6, mesmo critério Λ/δn, treino completo / teste real ---
n_total_final <- nrow(treino_final$X)
delta_n_final <- 1.5 * log(n_total_final)

contagens_final <- vector("list", k_final + 1)
contagens_final[[1]] <- table(treino_final$Y)
for (L in 1:k_final) {
  contextos <- apply(treino_final$X[, (k_final - L + 1):k_final, drop = FALSE], 1, paste, collapse = "")
  contagens_final[[L + 1]] <- table(contextos, treino_final$Y)
}

preditos_arvore_final <- apply(teste_final$X, 1, prever_arvore_oficial,
                                contagens3 = contagens_final, d_max = k_final,
                                delta_n = delta_n_final, k = k_final)
reais_arvore_final <- teste_final$Y

cat("Árvore (d=6, teste real) - Acurácia:", round(mean(preditos_arvore_final == reais_arvore_final), 3),
    "| F1-Macro:", round(f1_macro(preditos_arvore_final, reais_arvore_final), 3), "\n")
