# script só pra checar o ano de coleta das sequências (não mexe em nada do resto)

ids_brasil <- c("PQ720440.1","PV358396.1","PV358398.1","KU298880.1","KU298881.1","KU298882.1",
                "KU298883.1","KU298885.1","KP874717.1","KP874718.1","KP874719.1","KP212150.1",
                "KP212151.1","KP212152.1","KP212153.1","KP212154.1","KP212155.1","KP212156.1",
                "KP212157.1","KP212158.1","KP212159.1","KP874716.1","HM057182.1")

ids_europa <- c("JQ067943.1","KY549166.1","KY549176.1","KY549202.1","KY549208.1","KY549213.1",
                "KY549231.1","KY549235.1","KY549244.1","KY549251.1","KY549258.1","KY549265.1",
                "KY549269.1","KY549282.1","OP751597.1","OP751605.1","OP751630.1","OP751646.1",
                "PV051146.1","PV426497.1","PV426503.1","PV426507.1","PV809648.1")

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

datas_brasil <- buscar_datas(ids_brasil)
datas_europa <- buscar_datas(ids_europa)

print(datas_brasil)
print(datas_europa)
