# CRIANDO AS ÁRVORES - ALGORITMO CONTEXTO - BRASIL!!!! 
# INFERÊNCIA EM CADEIAS DE MARKOV DE ORDEM VARIÁVEL COM APLICAÇÕES EM DNA

# PACOTES

# PACOTES
install.packages("BiocManager")
BiocManager::install("Biostrings")

library(BiocManager)
library(Biostrings)

# -----------------------------------------------------------------------------
# Bancos de dados

setwd("C:/Users/Usuário/Desktop/UnB/TCC/TCC2 apoio")

brasil <- readDNAStringSet("brazil_hpv16_complete_n23.fasta")
europa_completa <- readDNAStringSet("europe_all_n377.fasta")
paises <- read.csv("europe_paises.csv")

length(brasil)          # 23
length(europa_completa) # 377


table(paises$country) 
# croacia (4), frança (33), alemanha (1), letonia (15), luxemburgo (2), 
# paises baixos (166), russia (20), espanha (1), suiça (2) e uk (133)


# aqui eu posso juntar europa com seus países (caso o lucas ache interessante 
# escolher apenas um país)  ---> merged é a função se não me engano


# SORTEANDO A AMOSTRA DA EUROPA:

set.seed(42)

europa_amostra <- europa_completa[sample(seq_along(europa_completa), 23)]

length(europa_amostra) 

## conferindo bases
conferir_bases <- function(arquivo) {
  linhas <- readLines(arquivo)
  linhas <- linhas[!grepl("^>", linhas)]
  seq_total <- toupper(paste(linhas, collapse = ""))
  tabela <- table(strsplit(seq_total, "")[[1]])
  print(tabela)
}

conferir_bases("brazil_hpv16_complete_n23.fasta") # k=8, m=4, n=236, r=10, w=12, y=15
conferir_bases("europe_sample_n23.fasta") # n=13
conferir_bases("franca_sample_n23.fasta") # y=1

# ------------------------------------------------------------------------------
# CONSTRUÇÃO DA FUNÇÃO -- ALGORITMO CONTEXTO
# ------------------------------------------------------------------------------


# "preparaçaõ" 
algoritmo_contexto <- function(x, d, C, alphabet) { 
  n <- length(x); delta_n <- C * log(n); k <- length(alphabet) #limiar utilizado na parte 2
  alpha_chr <- as.character(alphabet)
  key <- function(s) if (length(s) == 0) "RAIZ" else paste(s, collapse = ",")
  
  # Parte 1: "frequência" dos nucleotídeos
  
  N <- new.env(hash = TRUE); Vs <- new.env(hash = TRUE)
  for (i in (d + 1):n) {
    a <- x[i]; if (is.na(a)) next
    for (L in 0:d) {
      s <- if (L == 0) integer(0) else x[(i - L):(i - 1)]
      if (L > 0 && anyNA(s)) next
      kk <- key(s)
      if (is.null(N[[kk]])) { N[[kk]] <- setNames(rep(0L, k), alpha_chr); Vs[[kk]] <- s }
      N[[kk]][as.character(a)] <- N[[kk]][as.character(a)] + 1L
    }  # aqui basicamente estamos vendo as frequências, desde d=1 até d=d, a= veio depois, kk= contexto
  }
  
  keys_all <- ls(N) # todos os contextos que aparecem no genoma
  Ntot <- function(kk) sum(N[[kk]])  # quantas vexes cada contexto apareceu
  phat <- function(kk) { tot <- Ntot(kk); if (tot == 0) return(setNames(rep(1/k, k), alpha_chr)); N[[kk]] / tot } #freq
  kl <- function(p, q) { idx <- p > 0; if (any(q[idx] <= 0)) return(Inf); sum(p[idx] * log(p[idx] / q[idx])) } # kullback leibler
  lens <- vapply(keys_all, function(kk) length(Vs[[kk]]), integer(1)) # guarda o tamanho de cada contexto
  
  
  
  # Parte 2: PODAAAA!!!!!!!!!!!! --> aqui vai ser utilizado as infos da parte 1 
  
  Cw <- new.env(hash = TRUE)
  for (L in d:0) { # profundidade de d até 0 (decrescente)
    keys_L <- keys_all[lens == L]
    for (kk in keys_L) {
      s <- Vs[[kk]]
      if (Ntot(kk) <= 1 || L == d) { Cw[[kk]] <- 0L; next } # decide a comparação (depende do tamanho e qnts vzs apareceu)
      child_keys <- character(0)
      for (b in alphabet) { ck <- key(c(b, s)); if (!is.null(N[[ck]])) child_keys <- c(child_keys, ck) }
      if (length(child_keys) == 0) { Cw[[kk]] <- 0L; next } # procura versões parecidas dos contextos (mais longas etc)
      ps <- phat(kk); lam <- 0 # aqui começa a comparação KL
      for (ck in child_keys) lam <- lam + Ntot(ck) * kl(phat(ck), ps)
      teste <- as.integer(lam >= delta_n) # se a comparação foi muito diferente não poda (1) 
      child_max <- max(vapply(child_keys, function(ck) Cw[[ck]], integer(1)))
      Cw[[kk]] <- max(teste, child_max)
    }
  }
  
  
  # Parte 3: árvore final!!! 
  
  arvore <- list() # guarda a árvore final
  walk <- function(s) { #função que vamos descendo na árvore para achar os contextos
    kk <- key(s)
    if (is.null(N[[kk]])) return(invisible()) # se o contexto nunca apareceu ignoramos
    if (Cw[[kk]] == 0L) { arvore[[length(arvore) + 1]] <<- s; return(invisible()) } # decisão: parar por aqui - guardamos o contexto
    for (b in alphabet) walk(c(b, s)) # decisão: continuar, olhamos mais 1 passo pra trás 
  }
  walk(integer(0)) #busca pelo contexto (vazio) que será a raiz
  
  list(arvore = arvore, probs = lapply(arvore, function(s) phat(key(s))), delta_n = delta_n, n = n)
  #monta o resultado, vamos considerar o limiar, n, probab... etc
}
  
  

# ------------------------------------------------------------------------------
# -- SIMULANDO UMA ÁRVORE -- teste de validação (árvore conhecida = tcc1 praticamente)
# ------------------------------------------------------------------------------

# árvore conhecida {0,01,11}

set.seed(42)
simula_arvore <- function(n, p0=0.3, p01=0.5, p11=0.8) {
  x <- integer(n); x[1] <- sample(0:1,1); x[2] <- sample(0:1,1)
  for (i in 3:n) {
    p <- if (x[i-1]==0) p0 else if (x[i-2]==0) p01 else p11
    x[i] <- if (runif(1) < p) 0 else 1
  }
  x
}
x_teste <- simula_arvore(5000)
res_teste <- algoritmo_contexto(x_teste, d=4, C=1, alphabet=0:1)
arvore_txt <- sort(vapply(res_teste$arvore, function(s) paste(s, collapse=""), character(1)))
arvore_txt # "0" "01" "11" --> então deu certo

# ------------------------------------------------------------------------------
# simulando com n's e c's diferentes (?)
# ------------------------------------------------------------------------------

arvore_verdadeira <- c("0", "01", "11")

# roda "reps" simulações pra um dado (n, C) e retorna a proporção que recuperou a árvore certa
taxa_recuperacao <- function(n, C, reps = 50) {
  acertos <- 0
  for (r in 1:reps) {
    x <- simula_arvore(n)
    res <- algoritmo_contexto(x, d = 4, C = C, alphabet = 0:1)
    arvore_txt <- sort(vapply(res$arvore, function(s) paste(s, collapse = ""), character(1)))
    if (identical(arvore_txt, arvore_verdadeira)) acertos <- acertos + 1
  }
  acertos / reps
}

# --- variando n, com C fixo em 1 (valida a consistência: mais dados, mais acerto) ---
ns <- c(100, 500, 1000, 5000)
taxas_n <- sapply(ns, function(n) taxa_recuperacao(n, C = 1))
resultados_n <- data.frame(n = ns, taxa_recuperacao = taxas_n)
resultados_n

# --- variando C, com n fixo em 5000 (valida a escolha de C: nem pouco, nem muito) ---
Cs <- c(0.1, 0.25, 0.5, 1, 1.5, 2, 3)
taxas_C <- sapply(Cs, function(C) taxa_recuperacao(n = 5000, C = C))
resultados_C <- data.frame(C = Cs, taxa_recuperacao = taxas_C)
resultados_C


# ------------------------------------------------------------------------------
# APLICANDO NOS GENOMAS DO BRASIL
# ------------------------------------------------------------------------------

mapa <- c(A=0L, C=1L, G=2L, T=3L) # transformando em números
d_escolhido <- 3; C_escolhido <- 1# testei c=1 porque era o mais plausível no momento, testar outros!
# ou será que existe uma forma melhor de definir?

resultados_brasil <- vector("list", length(brasil))
names(resultados_brasil) <- names(brasil)

for (i in seq_along(brasil)) { 
  x <- unname(mapa[strsplit(as.character(brasil[[i]]), "")[[1]]])
  res <- algoritmo_contexto(x, d=d_escolhido, C=C_escolhido, alphabet=0:3)
  letras <- c("A","C","G","T")
  contextos_txt <- vapply(res$arvore, function(s) if(length(s)==0) "(vazio)" else paste(letras[s+1], collapse=""), character(1))
  resultados_brasil[[i]] <- list(accession=names(brasil)[i], n_contextos=length(res$arvore),
                                 altura_max=max(vapply(res$arvore, length, integer(1))),
                                 contextos=sort(contextos_txt), probs=res$probs)
  cat(i, names(brasil)[i], "contextos=", length(res$arvore), "\n")
}

alturas <- sapply(resultados_brasil, function(r) r$altura_max)
table(alturas) # todas deram 6..... o que fazer? (altura máxima)

assinatura_brasil <- sapply(resultados_brasil, function(r) paste(r$contextos, collapse = ","))
table(assinatura_brasil)

# vendo os contextos:

resultados_brasil[[1]]$contextos
resultados_brasil[[2]]$contextos
resultados_brasil[[3]]$contextos
resultados_brasil[[4]]$contextos
resultados_brasil[[5]]$contextos
resultados_brasil[[6]]$contextos
resultados_brasil[[7]]$contextos
resultados_brasil[[8]]$contextos
resultados_brasil[[9]]$contextos
resultados_brasil[[10]]$contextos
resultados_brasil[[11]]$contextos
resultados_brasil[[12]]$contextos
resultados_brasil[[13]]$contextos
resultados_brasil[[14]]$contextos
resultados_brasil[[15]]$contextos
resultados_brasil[[16]]$contextos
resultados_brasil[[17]]$contextos
resultados_brasil[[18]]$contextos
resultados_brasil[[19]]$contextos
resultados_brasil[[20]]$contextos
resultados_brasil[[21]]$contextos
resultados_brasil[[22]]$contextos
resultados_brasil[[23]]$contextos
