# script só pra checar o ano de coleta das sequências da amostra França (N=23)
# mesmo formato do ver_datas_coleta.R já usado pro Brasil e pra Europa

ids_franca <- c("PV051119.1","PV051144.1","PV051129.1","PV051122.1","PV051137.1",
                 "PV051145.1","PV051136.1","PV051134.1","PV051143.1","PV051126.1",
                 "PV051149.1","PV051123.1","PV051133.1","PV051139.1","PV051148.1",
                 "PV051147.1","PV051121.1","PV051128.1","PV051135.1","PV051130.1",
                 "PV051142.1","PV051141.1","PV051131.1")

buscar_datas <- function(ids) {
  url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=",
                paste(ids, collapse=","), "&rettype=gb&retmode=text")
  txt <- readLines(url, warn=FALSE)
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

datas_franca <- buscar_datas(ids_franca)

print(datas_franca)
