# ============================================================
# COMPARAÇÃO FINAL — LSTM vs. Árvore de Contexto, Europa
# (mesmo método do Brasil, ver comparacao_final.R)
#
# Mesmo k = d pros dois métodos, escolhido por VALIDAÇÃO (nunca
# olhando o teste), e mesmo critério de poda (Λ/δn) em todas as
# árvores.
# ============================================================

setwd("C:/Users/Usuário/Desktop/UnB/TCC/códigos")
source("funcoes_base.R")

pasta_dados <- "C:/Users/Usuário/Desktop/UnB/TCC/TCC2 apoio/"
seqs_europa <- ler_fasta(paste0(pasta_dados, "europe_sample_n23.fasta"))
cod_europa  <- lapply(seqs_europa, codificar)

# --- split treino/teste por genoma inteiro ---
set.seed(42)
n_genomas         <- length(cod_europa)
idx_treino_europa <- sort(sample(seq_len(n_genomas), 18))
idx_teste_europa  <- setdiff(seq_len(n_genomas), idx_treino_europa)

# --- dentro do treino, reserva pra validação (não toca nos 5 de teste) ---
set.seed(42)
idx_treino_sub_europa <- sort(sample(idx_treino_europa, 14))
idx_val_europa         <- setdiff(idx_treino_europa, idx_treino_sub_europa)

cat("Treino:", length(idx_treino_sub_europa), "| Validação:", length(idx_val_europa), "\n")

# ------------------------------------------------------------
# 1) Funções do sweep: treinar e avaliar cada método num dado k=d
# ------------------------------------------------------------

treinar_avaliar_lstm_europa <- function(k, epocas = 5, batch_size = 256) {
  treino_jan <- montar_janelas(cod_europa[idx_treino_sub_europa], k)
  val_jan    <- montar_janelas(cod_europa[idx_val_europa], k)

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

# nota: aqui o n do delta_n = C*log(n) usa o total de janelas da base
# treino-validação deste sweep (mesma escolha deliberada feita no Brasil).
treinar_avaliar_arvore_europa <- function(d_max, C = 1.5) {
  treino_jan <- montar_janelas(cod_europa[idx_treino_sub_europa], d_max)
  val_jan    <- montar_janelas(cod_europa[idx_val_europa], d_max)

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
resultados_sweep_europa <- data.frame()

for (kk in valores_k) {
  res_lstm <- treinar_avaliar_lstm_europa(kk)
  res_arvore <- treinar_avaliar_arvore_europa(kk)

  resultados_sweep_europa <- rbind(resultados_sweep_europa, data.frame(
    k_d = kk,
    metodo = c("LSTM", "Árvore"),
    acuracia = c(res_lstm$acuracia, res_arvore$acuracia),
    f1_macro = c(res_lstm$f1, res_arvore$f1)
  ))
  cat("k=d =", kk, "feito (Europa)\n")
}

print(resultados_sweep_europa)

# ------------------------------------------------------------
# 3) Diagnóstico do d=9: ele "trapaceia" por memorização?
#    (mesmo teste feito no Brasil — confere se o salto em d=9
#    também acontece aqui, e se é pelo mesmo motivo)
# ------------------------------------------------------------

d_check <- 9
treino_d9_europa <- montar_janelas(cod_europa[idx_treino_sub_europa], d_check)
val_d9_europa    <- montar_janelas(cod_europa[idx_val_europa], d_check)

contextos_treino_europa <- unique(apply(treino_d9_europa$X, 1, paste, collapse = ""))
contextos_val_europa    <- apply(val_d9_europa$X, 1, paste, collapse = "")

cobertura_europa <- mean(contextos_val_europa %in% contextos_treino_europa)
cat("Fração de contextos de validação (d=9) já vistos no treino (Europa):", round(cobertura_europa, 3), "\n")

# ------------------------------------------------------------
# 4) Avaliação final no conjunto de TESTE real, com k = d = 6
#    >>> SÓ FAZ SENTIDO RODAR DEPOIS DE CONFIRMAR, COM O RESULTADO
#        DO BRASIL, QUE k=d=6 CONTINUA SENDO O VALOR CERTO AQUI
#        TAMBÉM (confira o item 3 acima antes de usar k=6 de olhos
#        fechados — se a cobertura em d=9 (ou mesmo d=6) for muito
#        alta aqui também, pode ser preciso usar outro valor). <<<
# ------------------------------------------------------------

k_final <- 6
treino_final_europa <- montar_janelas(cod_europa[idx_treino_europa], k_final)
teste_final_europa  <- montar_janelas(cod_europa[idx_teste_europa],  k_final)

# --- LSTM, k=6, treino completo (18 genomas) / teste real (5 genomas) ---
x_tr <- torch_tensor(treino_final_europa$X + 1L, dtype = torch_long())
y_tr <- torch_tensor(treino_final_europa$Y + 1L, dtype = torch_long())
x_te <- torch_tensor(teste_final_europa$X + 1L, dtype = torch_long())
y_te <- torch_tensor(teste_final_europa$Y + 1L, dtype = torch_long())

modelo_final_europa <- modelo_lstm()
otimizador_final_europa <- optim_adam(modelo_final_europa$parameters, lr = 0.001)
n_tr <- x_tr$size(1)

for (ep in seq_len(5)) {
  perm <- as.integer(torch_randperm(n_tr)) + 1L
  for (b in seq(1, n_tr, by = 256)) {
    idx <- perm[b:min(b + 256 - 1, n_tr)]
    otimizador_final_europa$zero_grad()
    saida <- modelo_final_europa(x_tr[idx, ])
    perda <- nnf_cross_entropy(saida, y_tr[idx])
    perda$backward()
    otimizador_final_europa$step()
  }
}

modelo_final_europa$eval()
saida_te <- modelo_final_europa(x_te)
preditos_lstm_final_europa <- as.numeric(saida_te$argmax(dim = 2)) - 1L
reais_final_europa <- as.numeric(y_te) - 1L

cat("LSTM (k=6, teste real, Europa) - Acurácia:", round(mean(preditos_lstm_final_europa == reais_final_europa), 3),
    "| F1-Macro:", round(f1_macro(preditos_lstm_final_europa, reais_final_europa), 3), "\n")

# --- Árvore de contexto, d=6, mesmo critério Λ/δn, treino completo / teste real ---
n_total_final_europa <- nrow(treino_final_europa$X)
delta_n_final_europa <- 1.5 * log(n_total_final_europa)

contagens_final_europa <- vector("list", k_final + 1)
contagens_final_europa[[1]] <- table(treino_final_europa$Y)
for (L in 1:k_final) {
  contextos <- apply(treino_final_europa$X[, (k_final - L + 1):k_final, drop = FALSE], 1, paste, collapse = "")
  contagens_final_europa[[L + 1]] <- table(contextos, treino_final_europa$Y)
}

preditos_arvore_final_europa <- apply(teste_final_europa$X, 1, prever_arvore_oficial,
                                       contagens3 = contagens_final_europa, d_max = k_final,
                                       delta_n = delta_n_final_europa, k = k_final)
reais_arvore_final_europa <- teste_final_europa$Y

cat("Árvore (d=6, teste real, Europa) - Acurácia:", round(mean(preditos_arvore_final_europa == reais_arvore_final_europa), 3),
    "| F1-Macro:", round(f1_macro(preditos_arvore_final_europa, reais_arvore_final_europa), 3), "\n")
