# script pra pegar o collection_date de TODOS os 377 genomas da Europa
# (população completa, não só a amostra de 23) -- salva num CSV porque é
# gente demais pra só imprimir no console

# lê a lista de accessions que já está salva na pasta (377 linhas, sem versão)
accessions <- readLines("europe_all_accessions.txt")
accessions <- accessions[accessions != ""]

buscar_datas <- function(ids) {
  url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=",
                paste(ids, collapse=","), "&rettype=gb&retmode=text")
  txt <- tryCatch(readLines(url, warn=FALSE), error=function(e) NULL)
  if (is.null(txt)) {
    return(data.frame(accession=ids, collection_date=NA, country=NA))
  }
  registros <- split(txt, cumsum(grepl("^LOCUS", txt)))
  out <- data.frame(accession=character(), collection_date=character(), country=character())
  for (r in registros) {
    acc <- sub(".*ACCESSION\\s+", "", grep("^ACCESSION", r, value=TRUE)[1])
    cd  <- grep("/collection_date=", r, value=TRUE)
    cd  <- if (length(cd)) gsub(".*collection_date=\"|\"", "", cd[1]) else NA
    co  <- grep("/country=", r, value=TRUE)
    co  <- if (length(co)) gsub(".*country=\"|\"", "", co[1]) else NA
    out <- rbind(out, data.frame(accession=acc, collection_date=cd, country=co))
  }
  out
}

# manda em lotes de 50 pra não estourar o limite de tamanho da URL do NCBI,
# com uma pausa entre lotes pra respeitar o limite de requisições (sem API key, NCBI
# pede no máximo ~3 por segundo)
lote <- 50
n <- length(accessions)
resultados <- list()
for (i in seq(1, n, by = lote)) {
  fim <- min(i + lote - 1, n)
  cat("Buscando", i, "a", fim, "de", n, "...\n")
  resultados[[length(resultados) + 1]] <- buscar_datas(accessions[i:fim])
  Sys.sleep(1)
}

datas_europa_completa <- do.call(rbind, resultados)

write.csv(datas_europa_completa, "datas_coleta_europa_377.csv", row.names = FALSE)

cat("\nPronto. Salvo em datas_coleta_europa_377.csv\n")
cat("Preenchidas:", sum(!is.na(datas_europa_completa$collection_date)), "de", nrow(datas_europa_completa), "\n")

print(table(datas_europa_completa$collection_date, useNA = "ifany"))
