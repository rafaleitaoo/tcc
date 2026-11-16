# ============================================================
# Funções base — Brasil: LSTM vs. Árvore de Contexto
# Usado tanto no rascunho (rascunho_primeiras_tentativas.R)
# quanto na comparação final (comparacao_final.R).
# ============================================================

library(torch)

# --- leitura de FASTA ---
ler_fasta <- function(caminho) {
  linhas <- readLines(caminho)
  inicios <- which(startsWith(linhas, ">"))
  fins <- c(inicios[-1] - 1, length(linhas))
  seqs <- mapply(function(i, f) paste(linhas[(i + 1):f], collapse = ""),
                 inicios, fins)
  unname(seqs)
}

# --- codificação das bases (A=0, C=1, G=2, T=3) ---
mapa <- c(A = 0L, C = 1L, G = 2L, T = 3L)

codificar <- function(s) {
  chars <- strsplit(s, "")[[1]]
  chars <- chars[chars %in% names(mapa)]  # aqui é só para caso tenha alguma letra que não seja ACTG.
  unname(mapa[chars])
}

# --- janela deslizante: cada linha de X é o contexto, Y é a base seguinte ---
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

# --- modelo: embedding -> LSTM -> camada linear -> 4 classes (A,C,G,T) ---
modelo_lstm <- nn_module(
  "ModeloDNA",
  initialize = function(vocab = 4, emb_dim = 8, hidden = 32) {
    self$emb  <- nn_embedding(vocab, emb_dim)
    self$lstm <- nn_lstm(emb_dim, hidden, batch_first = TRUE)
    self$fc   <- nn_linear(hidden, vocab)
  },
  forward = function(x) {
    out <- self$emb(x)
    out <- self$lstm(out)[[1]]
    ultimo <- out[, dim(out)[2], ]
    self$fc(ultimo)
  }
)

# --- métricas: acurácia trata tudo igual; f1_macro dá peso igual pras 4 bases,
# mesmo as mais raras (ao contrário da acurácia, que é dominada pela base mais comum) ---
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

# --- estatística Λ do Algoritmo Contexto: compara a distribuição do contexto
# filho (mais longo) com a do pai (um símbolo mais curto, tirando a base mais antiga) ---
estatistica_lambda <- function(contagem_filho, contagem_pai_vetor) {
  n_filho <- sum(contagem_filho)
  if (n_filho == 0) return(0)
  p_pai <- contagem_pai_vetor / sum(contagem_pai_vetor)
  p_filho <- contagem_filho / n_filho
  termos <- ifelse(contagem_filho > 0 & p_pai > 0,
                   contagem_filho * log(p_filho / p_pai), 0)
  2 * sum(termos)
}

# --- previsão pela árvore de contexto "oficial": tenta o contexto mais
# longo primeiro; só mantém esse contexto se Λ > δn (senão encurta e tenta de novo) ---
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
