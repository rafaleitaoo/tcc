# CRIANDO AS ÁRVORES - ALGORITMO CONTEXTO - FRANÇA!!!! 
# INFERÊNCIA EM CADEIAS DE MARKOV DE ORDEM VARIÁVEL COM APLICAÇÕES EM DNA

# Amostra França
paises <- read.csv("europe_paises.csv")
franca_ids <- paises$accession[paises$country == "France"]
length(franca_ids) # 33

europa_completa <- readDNAStringSet("europe_all_n377.fasta")

# extrai só o accession (sem versão, sem descrição) pra comparar com o CSV
accession_id <- sub("\\..*", "", sub(" .*", "", names(europa_completa)))

franca_completa <- europa_completa[accession_id %in% franca_ids]
length(franca_completa) # 33

set.seed(42)
franca_amostra <- franca_completa[sample(seq_along(franca_completa), 23)]
length(franca_amostra) # 23

writeXStringSet(franca_amostra, filepath = "franca_sample_n23.fasta")



# ------------------------------------------------------------------------------

d_escolhido <- 3; C_escolhido <- 1
resultados_franca <- vector("list", length(franca_amostra))
names(resultados_franca) <- names(franca_amostra)

for (i in seq_along(franca_amostra)) {
  x <- unname(mapa[strsplit(as.character(franca_amostra[[i]]), "")[[1]]])
  res <- algoritmo_contexto(x, d=d_escolhido, C=C_escolhido, alphabet=0:3)
  letras <- c("A","C","G","T")
  contextos_txt <- vapply(res$arvore, function(s) if(length(s)==0) "(vazio)" 
                          else paste(letras[s+1], collapse=""), character(1))
  resultados_franca[[i]] <- list(accession=names(franca_amostra)[i], n_contextos=length(res$arvore),
                                     altura_max=max(vapply(res$arvore, length, integer(1))),
                                     contextos=sort(contextos_txt), probs=res$probs)
  cat(i, names(franca_amostra)[i], "contextos=", length(res$arvore), "\n")
}


assinatura_franca <- sapply(resultados_franca, function(r) paste(r$contextos, collapse = ","))
table(assinatura_franca)
split(names(resultados_franca), assinatura_franca)
