# CÓDIGO INICIAL - REDES NEURAIS 

install.packages("torch")
library(torch)

# REDES NEURAIS TCC ---- LSTM

mapa <- c(A = 0L, C = 1L, G = 2L, T = 3L) # letras --> números

codificar <- function(s) { # função da codificação
  chars <- strsplit(s, "")[[1]]
  chars <- chars[chars %in% names(mapa)]  # aqui é só para caso tenha alguma letra que não seja ACTG. 
  unname(mapa[chars])
}

codificar("AGGATAC") # [1] 0 2 2 0 3 0 1 --> correto

# montando função 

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

#  testeeeeeeeeeeeeeeee
exemplo <- codificar("ACGTACG")
resultado <- montar_janelas(list(exemplo), k = 3)
print(resultado$X)
print(resultado$Y)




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

# criando um modelo real?

modelo <- modelo_lstm()

x_exemplo <- torch_tensor(resultado$X + 1L, dtype = torch_long())
saida <- modelo(x_exemplo)
print(saida)
print(dim(saida))
