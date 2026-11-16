# recalcula as matrizes de transição médias (Brasil, França, Europa)
# versão limpa e autocontida, pra registro e reprodutibilidade no apêndice do TCC

setwd("C:/Users/Usuário/Desktop/UnB/TCC/TCC2 apoio")
library(Biostrings)

# ------------------------------------------------------------------------------
# ALGORITMO CONTEXTO (mesma função já usada no resto do trabalho)
# ------------------------------------------------------------------------------

algoritmo_contexto <- function(x, d, C, alphabet) {
  n <- length(x); delta_n <- C * log(n); k <- length(alphabet)
  alpha_chr <- as.character(alphabet)
  key <- function(s) if (length(s) == 0) "RAIZ" else paste(s, collapse = ",")

  N <- new.env(hash = TRUE); Vs <- new.env(hash = TRUE)
  for (i in (d + 1):n) {
    a <- x[i]; if (is.na(a)) next
    for (L in 0:d) {
      s <- if (L == 0) integer(0) else x[(i - L):(i - 1)]
      if (L > 0 && anyNA(s)) next
      kk <- key(s)
      if (is.null(N[[kk]])) { N[[kk]] <- setNames(rep(0L, k), alpha_chr); Vs[[kk]] <- s }
      N[[kk]][as.character(a)] <- N[[kk]][as.character(a)] + 1L
    }
  }

  keys_all <- ls(N)
  Ntot <- function(kk) sum(N[[kk]])
  phat <- function(kk) { tot <- Ntot(kk); if (tot == 0) return(setNames(rep(1/k, k), alpha_chr)); N[[kk]] / tot }
  kl <- function(p, q) { idx <- p > 0; if (any(q[idx] <= 0)) return(Inf); sum(p[idx] * log(p[idx] / q[idx])) }
  lens <- vapply(keys_all, function(kk) length(Vs[[kk]]), integer(1))

  Cw <- new.env(hash = TRUE)
  for (L in d:0) {
    keys_L <- keys_all[lens == L]
    for (kk in keys_L) {
      s <- Vs[[kk]]
      if (Ntot(kk) <= 1 || L == d) { Cw[[kk]] <- 0L; next }
      child_keys <- character(0)
      for (b in alphabet) { ck <- key(c(b, s)); if (!is.null(N[[ck]])) child_keys <- c(child_keys, ck) }
      if (length(child_keys) == 0) { Cw[[kk]] <- 0L; next }
      ps <- phat(kk); lam <- 0
      for (ck in child_keys) lam <- lam + Ntot(ck) * kl(phat(ck), ps)
      teste <- as.integer(lam >= delta_n)
      child_max <- max(vapply(child_keys, function(ck) Cw[[ck]], integer(1)))
      Cw[[kk]] <- max(teste, child_max)
    }
  }

  arvore <- list()
  walk <- function(s) {
    kk <- key(s)
    if (is.null(N[[kk]])) return(invisible())
    if (Cw[[kk]] == 0L) { arvore[[length(arvore) + 1]] <<- s; return(invisible()) }
    for (b in alphabet) walk(c(b, s))
  }
  walk(integer(0))

  list(arvore = arvore, probs = lapply(arvore, function(s) phat(key(s))), delta_n = delta_n, n = n)
}

# ------------------------------------------------------------------------------
# ESTIMAÇÃO POR GRUPO
# ------------------------------------------------------------------------------
# IMPORTANTE: aqui o contexto e a probabilidade de cada genoma são ordenados
# JUNTOS (pelo mesmo vetor de ordenação), pra garantir que contextos[k] e
# probs[[k]] sempre correspondam ao mesmo contexto. Nos scripts exploratórios
# anteriores (código das árvvores.R / codigo das arvores - europa.R / frança.R),
# "contextos" era ordenado com sort() mas "probs" ficava na ordem original de
# construção da árvore -- os dois campos não estavam alinhados dentro do mesmo
# resultado. Não dá pra saber se isso afetou as matrizes já calculadas (o
# código que monta a matriz média a partir disso não ficou salvo), mas vale
# conferir se os números batem com o que já está no relatório.

mapa <- c(A = 0L, C = 1L, G = 2L, T = 3L)
letras <- c("A", "C", "G", "T")
d_escolhido <- 3; C_escolhido <- 1.5

estimar_grupo <- function(fasta_file, n_amostra = NULL, seed = 42) {
  seqs <- readDNAStringSet(fasta_file)
  if (!is.null(n_amostra)) {
    set.seed(seed)
    seqs <- seqs[sample(seq_along(seqs), n_amostra)]
  }
  resultados <- vector("list", length(seqs))
  names(resultados) <- names(seqs)
  for (i in seq_along(seqs)) {
    x <- unname(mapa[strsplit(as.character(seqs[[i]]), "")[[1]]])
    res <- algoritmo_contexto(x, d = d_escolhido, C = C_escolhido, alphabet = 0:3)
    contextos_txt <- vapply(res$arvore, function(s)
      if (length(s) == 0) "(vazio)" else paste(letras[s + 1], collapse = ""),
      character(1))
    ord <- order(contextos_txt)
    resultados[[i]] <- list(
      accession = names(seqs)[i],
      contextos = contextos_txt[ord],
      probs     = res$probs[ord]
    )
    cat(i, names(seqs)[i], "contextos=", length(res$arvore), "\n")
  }
  resultados
}

# Brasil: população completa (23). França: amostra já salva (23, seed 42, ver
# "codigo das arvores - frança.R"). Europa: amostra de 23 dos 377, seed 42,
# mesmo procedimento usado em "codigo das arvores - europa.R".
resultados_brasil <- estimar_grupo("brazil_hpv16_complete_n23.fasta")
resultados_franca  <- estimar_grupo("franca_sample_n23.fasta")
resultados_europa  <- estimar_grupo("europe_all_n377.fasta", n_amostra = 23, seed = 42)

assinatura <- function(resultados) sapply(resultados, function(r) paste(r$contextos, collapse = ","))

assinatura_brasil <- assinatura(resultados_brasil)
assinatura_franca  <- assinatura(resultados_franca)
assinatura_europa  <- assinatura(resultados_europa)

cat("\nContagem de árvores distintas por grupo:\n")
print(table(assinatura_brasil))
print(table(assinatura_franca))
print(table(assinatura_europa))

# árvore padrão: a mais frequente entre os três grupos juntos
todas <- c(assinatura_brasil, assinatura_franca, assinatura_europa)
arvore_padrao <- names(sort(table(todas), decreasing = TRUE))[1]
contextos_padrao <- strsplit(arvore_padrao, ",")[[1]]
cat("\nÁrvore padrão (", length(contextos_padrao), "contextos ):\n")
print(contextos_padrao)

# ------------------------------------------------------------------------------
# MATRIZ DE TRANSIÇÃO MÉDIA (só com os genomas cuja árvore bate com a padrão)
# ------------------------------------------------------------------------------

matriz_media <- function(resultados, assinaturas, arvore_padrao) {
  idx <- which(assinaturas == arvore_padrao)
  cat("Genomas usados:", length(idx), "de", length(resultados), "\n")
  probs_list <- lapply(resultados[idx], function(r) r$probs)
  n_contextos <- length(probs_list[[1]])
  m <- matrix(0, nrow = n_contextos, ncol = 4,
              dimnames = list(resultados[[idx[1]]]$contextos, letras))
  for (k in seq_len(n_contextos)) {
    mat_k <- do.call(rbind, lapply(probs_list, function(p) p[[k]]))
    m[k, ] <- colMeans(mat_k)
  }
  m
}

matriz_brasil <- matriz_media(resultados_brasil, assinatura_brasil, arvore_padrao)
matriz_franca  <- matriz_media(resultados_franca,  assinatura_franca,  arvore_padrao)
matriz_europa  <- matriz_media(resultados_europa,  assinatura_europa,  arvore_padrao)

cat("\n--- Brasil ---\n"); print(round(matriz_brasil, 3))
cat("\n--- França ---\n"); print(round(matriz_franca, 3))
cat("\n--- Europa ---\n"); print(round(matriz_europa, 3))

save(matriz_brasil, matriz_franca, matriz_europa,
     resultados_brasil, resultados_franca, resultados_europa,
     file = "matrizes_transicao.RData")

cat("\nSalvo em matrizes_transicao.RData\n")
