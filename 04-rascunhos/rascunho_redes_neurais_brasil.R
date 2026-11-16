# REDES NEURAIS BRASIL!!!!!

# --- ler as sequências FASTA ---

setwd("C:/Users/Usuário/Desktop/UnB/TCC/TCC2 apoio")

ler_fasta <- function(caminho) {
  linhas <- readLines(caminho)
  inicios <- which(startsWith(linhas, ">"))
  fins <- c(inicios[-1] - 1, length(linhas))
  seqs <- mapply(function(i, f) paste(linhas[(i + 1):f], collapse = ""),
                 inicios, fins)
  unname(seqs)
}

seqs_brasil <- ler_fasta("brazil_hpv16_complete_n23.fasta")
cod_brasil <- lapply(seqs_brasil, codificar)

# --- split treino/teste por genoma inteiro (não por posição!) ---

set.seed(42)
n_genomas <- length(cod_brasil)
idx_treino <- sort(sample(seq_len(n_genomas), 18))
idx_teste  <- setdiff(seq_len(n_genomas), idx_treino)

k <- 10
treino_brasil <- montar_janelas(cod_brasil[idx_treino], k)
teste_brasil  <- montar_janelas(cod_brasil[idx_teste], k)

cat("Janelas de treino:", nrow(treino_brasil$X), "| janelas de teste:", nrow(teste_brasil$X), "\n")

# TREINO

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


# AVALIANDO O CONJUNTO DO TESTE 

modelo$eval()
saida_teste <- modelo(x_teste)
preditos <- as.numeric(saida_teste$argmax(dim = 2)) - 1L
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

cat("Acurácia:", round(acuracia, 3), "\n")
cat("F1-Macro:", round(f1_macro(preditos, reais), 3), "\n")


max_d <- 6  # mesmo teto já testado nas árvores de contexto

# tabela de contagens pra cada tamanho de contexto (de 1 a 6 letras)
contagens <- vector("list", max_d)
k <- ncol(treino_brasil$X)  # 10, no seu caso
for (L in 1:max_d) {
  contextos <- apply(treino_brasil$X[, (k - L + 1):k, drop = FALSE], 1, paste, collapse = "")
  contagens[[L]] <- table(contextos, treino_brasil$Y)
}

# previsão com "poda": tenta o contexto mais longo, encurta se não achar dados suficientes
prever_arvore <- function(janela, contagens, max_d, minimo = 5) {
  for (L in max_d:1) {
    ctx <- paste(tail(janela, L), collapse = "")
    tab <- contagens[[L]]
    if (ctx %in% rownames(tab)) {
      linha <- tab[ctx, ]
      if (sum(linha) >= minimo) {
        return(as.integer(names(which.max(linha))))
      }
    }
  }
  as.integer(names(which.max(table(treino_brasil$Y))))  # fallback: base mais comum no treino
}

preditos_arvore <- apply(teste_brasil$X, 1, prever_arvore, contagens = contagens, max_d = max_d)
reais_arvore <- teste_brasil$Y

acuracia_arvore <- mean(preditos_arvore == reais_arvore)
cat("Acurácia (árvore):", round(acuracia_arvore, 3), "\n")
cat("F1-Macro (árvore):", round(f1_macro(preditos_arvore, reais_arvore), 3), "\n")


# -------------------------------------------------------------------------------------------------------------------
# TESTE COM OS VALORES DAS ÁRVORES DE CONTEXTO ESCOLHIDAS!!!!!!!!! --------------------------------------------------
# -------------------------------------------------------------------------------------------------------------------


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

estatistica_lambda <- function(contagem_filho, contagem_pai_vetor) {
  n_filho <- sum(contagem_filho)
  if (n_filho == 0) return(0)
  p_pai <- contagem_pai_vetor / sum(contagem_pai_vetor)
  p_filho <- contagem_filho / n_filho
  termos <- ifelse(contagem_filho > 0 & p_pai > 0,
                   contagem_filho * log(p_filho / p_pai), 0)
  2 * sum(termos)
}

prever_arvore_oficial <- function(janela, contagens3, d_max, delta_n, k) {
  for (L in d_max:1) {
    ctx <- paste(tail(janela, L), collapse = "")
    tab_filho <- contagens3[[L + 1]]
    if (!(ctx %in% rownames(tab_filho))) next
    contagem_filho <- tab_filho[ctx, ]
    
    if (L == 1) {
      contagem_pai <- contagens3[[1]]
    } else {
      ctx_pai <- substring(ctx, 2)
      tab_pai <- contagens3[[L]]
      if (!(ctx_pai %in% rownames(tab_pai))) next
      contagem_pai <- tab_pai[ctx_pai, ]
    }
    
    lambda <- estatistica_lambda(contagem_filho, contagem_pai)
    if (lambda > delta_n) {
      return(as.integer(names(which.max(contagem_filho))))
    }
  }
  as.integer(names(which.max(contagens3[[1]])))
}

preditos_arvore3 <- apply(teste_brasil$X, 1, prever_arvore_oficial,
                          contagens3 = contagens3, d_max = d_max, delta_n = delta_n, k = k)
reais_arvore3 <- teste_brasil$Y

acuracia_arvore3 <- mean(preditos_arvore3 == reais_arvore3)
cat("Acurácia (árvore, d=3, C=1,5):", round(acuracia_arvore3, 3), "\n")
cat("F1-Macro (árvore, d=3, C=1,5):", round(f1_macro(preditos_arvore3, reais_arvore3), 3), "\n")





# ===========================================================
# Comparação justa LSTM vs. Árvore: mesmo k = d, escolhido por validação
# (reserva de dentro dos 18 genomas de treino; não toca nos 5 de teste)
# ===========================================================

set.seed(42)
idx_treino_sub <- sort(sample(idx_treino, 14))
idx_val        <- setdiff(idx_treino, idx_treino_sub)

cat("Treino:", length(idx_treino_sub), "| Validação:", length(idx_val), "\n")

# --- treina e avalia a LSTM pra um k específico ---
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

# --- treina e avalia a árvore de contexto pra um d_max específico ---
# nota: aqui o n do delta_n = C*log(n) usa o total de janelas da base de
# treino-validação deste sweep (não o n por genoma do relatório oficial) --
# escolha deliberada, documentada, porque este é um experimento preditivo
# à parte, separado da análise descritiva oficial (d=3, C=1,5).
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

# --- sweep: mesmo k = d pros dois métodos, só na validação ---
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


# TESTEEEEEEEEEEEEE (que o claude pediu)
d_check <- 9
treino_d9 <- montar_janelas(cod_brasil[idx_treino_sub], d_check)
val_d9    <- montar_janelas(cod_brasil[idx_val], d_check)

contextos_treino <- unique(apply(treino_d9$X, 1, paste, collapse = ""))
contextos_val    <- apply(val_d9$X, 1, paste, collapse = "")

cobertura <- mean(contextos_val %in% contextos_treino)
cat("Fração de contextos de validação (d=9) já vistos no treino:", round(cobertura, 3), "\n")
