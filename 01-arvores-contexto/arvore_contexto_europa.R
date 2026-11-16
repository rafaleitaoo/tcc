# CRIANDO AS ÁRVORES - ALGORITMO CONTEXTO - EUROPA!!! 
# INFERÊNCIA EM CADEIAS DE MARKOV DE ORDEM VARIÁVEL COM APLICAÇÕES EM DNA

setwd("C:/Users/Usuário/Desktop/UnB/TCC/TCC2 apoio")

europa_completa <- readDNAStringSet("europe_all_n377.fasta")
paises <- read.csv("europe_paises.csv")

length(europa_completa) # 377


table(paises$country) 
# croacia (4), frança (33), alemanha (1), letonia (15), luxemburgo (2), 
# paises baixos (166), russia (20), espanha (1), suiça (2) e uk (133)

# SORTEANDO A AMOSTRA DA EUROPA:

set.seed(42)

europa_amostra <- europa_completa[sample(seq_along(europa_completa), 23)]

length(europa_amostra) 


# ------------------------------------------------------------------------------
# simulando arvores

d_escolhido <- 3; C_escolhido <- 1

resultados_europa <- vector("list", length(europa_amostra))
names(resultados_europa) <- names(europa_amostra)

for (i in seq_along(europa_amostra)) {
  x <- unname(mapa[strsplit(as.character(europa_amostra[[i]]), "")[[1]]])
  res <- algoritmo_contexto(x, d=d_escolhido, C=C_escolhido, alphabet=0:3)
  letras <- c("A","C","G","T")
  contextos_txt <- vapply(res$arvore, function(s) if(length(s)==0) "(vazio)" 
                          else paste(letras[s+1], collapse=""), character(1))
  resultados_europa[[i]] <- list(accession=names(europa_amostra)[i], n_contextos=length(res$arvore),
                                     altura_max=max(vapply(res$arvore, length, integer(1))),
                                     contextos=sort(contextos_txt), probs=res$probs)
  cat(i, names(europa_amostra)[i], "contextos=", length(res$arvore), "\n")
}



assinatura_europa <- sapply(resultados_europa, function(r) paste(r$contextos, collapse = ","))
table(assinatura_europa)
split(names(resultados_europa), assinatura_europa)
