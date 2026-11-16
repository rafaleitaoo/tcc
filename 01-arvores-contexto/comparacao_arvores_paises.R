# COMPARANDO AS ÁRVORES BRASIL X FRANÇA X EUROPA


dados <- data.frame(
  assinatura = c(assinatura_brasil, assinatura_europa, assinatura_franca),
  local = c(rep("Brasil", length(assinatura_brasil)),
            rep("Europa", length(assinatura_europa)),
            rep("França", length(assinatura_franca)))
)

table(dados$assinatura, dados$local)
