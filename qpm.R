# =============================================================================
# QPM Brasil: modelo de hiatos trimestral, em um script só
#
# Baixa os dados públicos, monta a base trimestral, resolve o modelo com
# expectativas racionais, filtra hiatos e tendências (Kalman) e projeta o
# cenário base, sem julgamento. Grava os resultados em CSV e um gráfico.
#
# Rodar:   Rscript qpm.R
# Requer:  R >= 4.1 e o pacote jsonlite
# Entradas: premissas/eua.csv, com as trajetórias dos EUA (obrigatório)
#           premissas/premissas.csv, com as suas trajetórias de Brent, crescimento
#           potencial e câmbio real de equilíbrio (opcional)
# Saídas:  resultados/*.csv e resultados/painel.png
#          dados/*.csv (séries brutas; servem de reserva se uma fonte falhar)
#
# Origem: núcleo do FPAS (github.com/gabrielrega/fpas-qpm, v1.37.1). Mesmas
# equações, calibração e filtro. Fora daqui: tunes, satélites, blocos a jusante.
#
# Unidades internas: níveis em 100*log; taxas em 100*log(1 + r/100), % a.a.
# contínua; DLA_ = variação trimestral anualizada; D4L_ = em quatro trimestres.
# Os CSVs de resultado saem em % a.a. comum, R$/US$ e US$/barril.
# =============================================================================

library(jsonlite)
options(timeout = 180, stringsAsFactors = FALSE)
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))   # servidores sem localidade definida

INICIO         <- "2004Q1"   # primeiro trimestre da amostra
FIM            <- "2032Q4"   # último trimestre projetado
FAIXAS         <- c(70, 90)  # faixas de probabilidade, %
DECOMPOR_DESDE <- "2015Q1"
PRECOS_DE      <- "2026Q3"   # câmbio real em R$/US$ a preços deste trimestre
ARQ_EUA        <- "premissas/eua.csv"         # trajetórias dos EUA (obrigatório)
ARQ_PREMISSAS  <- "premissas/premissas.csv"   # demais trajetórias (opcional)
DIR_DADOS      <- "dados"
DIR_SAIDA      <- "resultados"

dir.create(DIR_DADOS, showWarnings = FALSE)
dir.create(DIR_SAIDA, showWarnings = FALSE)


# =============================================================================
# 1. Modelo: parâmetros, choques e equações
# =============================================================================

p <- list(
  # Curva IS
  b1 = 0.745,            # persistência do hiato
  b2 = 0.088,            # condições monetárias
  b3 = 0.216,            # hiato dos EUA
  b4 = 1.00,             # peso do juro real nas condições monetárias (resto: câmbio real)
  b5 = 0.081,            # impulso fiscal
  b6 = 0.094,            # hiato do spread de crédito
  rho_spr = 0.732, c_spr = 0.336,   # spread: persistência e resposta ao juro real
  # Curva de Phillips
  a1 = 0.802,            # inércia (inflação de 12 meses); resto: expectativa
  a2 = 0.149,            # custos marginais reais
  a3 = 0.494,            # peso do hiato nos custos marginais (resto: câmbio real)
  a4 = 0.041,            # repasse do não-núcleo ao núcleo
  w_x = 0.586,           # peso do núcleo no IPCA
  rho_n = 0.193,         # persistência do não-núcleo
  a_oil = 0.023, rho_oil = 0.17,    # petróleo: repasse e persistência
  # Regra de Taylor
  g1 = 0.80, g2 = 1.50, g3 = 0.50,  # suavização, inflação, hiato
  k_meta = 0.5,          # peso da meta do CMN na meta efetiva (resto: meta percebida)
  # Paridade de juros
  e1 = 0.242,            # componente adaptativo da expectativa cambial
  # Tendências e prêmio
  rho_g = 0.940, g_ss = 2.00,       # PIB potencial
  rho_tar = 0.995, c_cred = 0.008,  # meta percebida e credibilidade
  rho_e12 = 0.641,                  # cunha do Focus 12 meses
  rho_prem = 0.970, prem_ss = 5.75, # prêmio de risco
  rho_dz = 0.80, dz_ss = 0.00,      # câmbio real de equilíbrio
  # Fiscal
  rho_prim = 0.97, f_div = 0.03, f_cic = 0.00, div_ss = 80,
  f_prem = 0.03, f_prim = 0.25,
  # EUA
  rho_yrw = 0.80, rho_pirw = 0.60, pirw_ss = 2.00,
  rho_rsrw = 0.80, rho_rrrw = 0.95, rrrw_ss = 0.75
)
# Primário que estabiliza a dívida em div_ss, % do PIB
p$prim_ss <- p$div_ss / 100 * (p$rrrw_ss + p$dz_ss + p$prem_ss - p$g_ss)

# Desvios-padrão dos choques, nas unidades de cada equação
CHOQUES <- c(
  SHK_L_GDP_GAP = 1.27, SHK_L_GDP_BAR = 0.34, SHK_DLA_GDP_BAR = 0.50,
  SHK_DLA_CPIX = 1.75, SHK_DLA_POIL = 63.0, SHK_DLA_CPIN = 5.22,
  SHK_D4L_CPI_TAR = 0.15, SHK_D4L_CPI_META = 0.10,
  SHK_RS = 0.53, SHK_PREM = 0.38,
  SHK_DLA_Z_BAR = 0.49, SHK_L_Z_BAR = 5.80, SHK_L_Z = 3.12,
  SHK_L_GDP_RW_GAP = 1.20, SHK_DLA_CPI_RW = 2.36, SHK_RS_RW = 0.75, SHK_RR_RW_BAR = 0.24,
  SHK_PRIM = 0.95, SHK_DIV = 1.82,
  SHK_SPR_GAP = 0.63, SHK_SPR_BAR = 0.30,
  SHK_E12 = 0.47
)

# X{-1} é defasagem; X{+1} é a expectativa um trimestre à frente
EQUACOES <- c(
  # --- Demanda
  "L_GDP_GAP = b1*L_GDP_GAP{-1} - b2*MCI + b3*L_GDP_RW_GAP + b5*IMP + SHK_L_GDP_GAP",
  "MCI = b4*RR_GAP + (1-b4)*(-L_Z_GAP) + b6*SPR_GAP",
  "SPR = SPR_BAR + SPR_GAP",
  "SPR_BAR = SPR_BAR{-1} + SHK_SPR_BAR",
  "SPR_GAP = rho_spr*SPR_GAP{-1} + c_spr*RR_GAP + SHK_SPR_GAP",
  "L_GDP = L_GDP_BAR + L_GDP_GAP",
  "L_GDP_BAR = L_GDP_BAR{-1} + DLA_GDP_BAR/4 + SHK_L_GDP_BAR",
  "DLA_GDP_BAR = rho_g*DLA_GDP_BAR{-1} + (1-rho_g)*g_ss + SHK_DLA_GDP_BAR",
  "DLA_GDP = 4*(L_GDP - L_GDP{-1})",
  "D4L_GDP = L_GDP - L_GDP{-4}",
  # --- Inflação: núcleo (industriais + serviços) e não-núcleo (alimentos + administrados)
  "DLA_CPIX = a1*D4L_CPIX{-1} + (1-a1)*DLA_CPIX{+1} + a2*RMC + a4*(D4L_CPIN{-1} - D4L_CPIX{-1}) + SHK_DLA_CPIX",
  "RMC = a3*L_GDP_GAP + (1-a3)*L_Z_GAP",
  "DLA_CPIN = rho_n*DLA_CPIN{-1} + (1-rho_n)*DLA_CPIX + a_oil*(DLA_POIL_R + 4*(L_Z - L_Z{-1})) + SHK_DLA_CPIN",
  "DLA_POIL_R = rho_oil*DLA_POIL_R{-1} + SHK_DLA_POIL",
  "DLA_POIL = DLA_CPI_RW + DLA_POIL_R",
  "L_POIL = L_POIL{-1} + DLA_POIL/4",
  "DLA_CPI = w_x*DLA_CPIX + (1-w_x)*DLA_CPIN",
  "D4L_CPI = (DLA_CPI + DLA_CPI{-1} + DLA_CPI{-2} + DLA_CPI{-3})/4",
  "D4L_CPIX = (DLA_CPIX + DLA_CPIX{-1} + DLA_CPIX{-2} + DLA_CPIX{-3})/4",
  "D4L_CPIN = (DLA_CPIN + DLA_CPIN{-1} + DLA_CPIN{-2} + DLA_CPIN{-3})/4",
  "D4L_CPI_META = D4L_CPI_META{-1} + SHK_D4L_CPI_META",
  "D4L_CPI_TAR = rho_tar*D4L_CPI_TAR{-1} + (1-rho_tar)*D4L_CPI_META + c_cred*(D4L_CPI{-1} - D4L_CPI_TAR{-1}) + SHK_D4L_CPI_TAR",
  "E12 = D4L_CPI{+4} + W_E12",
  "W_E12 = rho_e12*W_E12{-1} + SHK_E12",
  # --- Política monetária e juro real
  "RS = g1*RS{-1} + (1-g1)*(RR_BAR + D4L_CPIX{+1} + g2*(D4L_CPIX{+3} - (1-k_meta)*D4L_CPI_TAR{+3} - k_meta*D4L_CPI_META{+3}) + g3*L_GDP_GAP) + SHK_RS",
  "RR = RS - D4L_CPI{+4}",
  "RR_GAP = RR - RR_BAR",
  "RR_BAR = RR_RW_BAR + DLA_Z_BAR + PREM",
  "PREM = rho_prem*PREM{-1} + (1-rho_prem)*(prem_ss + f_prem*(DIV - div_ss) + f_prim*(prim_ss - PRIM)) + SHK_PREM",
  # --- Fiscal
  "PRIM = rho_prim*PRIM{-1} + (1-rho_prim)*(prim_ss + f_div*(DIV{-1} - div_ss)) + SHK_PRIM",
  "PRIM_T = PRIM + f_cic*L_GDP_GAP",
  "IMP = PRIM{-4} - PRIM",
  "DIV = DIV{-1} + div_ss/400*(RS - DLA_CPI - DLA_GDP) - PRIM_T/4 + SHK_DIV",
  # --- Câmbio (alta = depreciação)
  "L_Z = (1-e1)*L_Z{+1} + e1*(L_Z{-1} + 2*DLA_Z_BAR/4) - (RR - RR_RW - PREM)/4 + SHK_L_Z",
  "L_Z_BAR = L_Z_BAR{-1} + DLA_Z_BAR/4 + SHK_L_Z_BAR",
  "DLA_Z_BAR = rho_dz*DLA_Z_BAR{-1} + (1-rho_dz)*dz_ss + SHK_DLA_Z_BAR",
  "L_Z_GAP = L_Z - L_Z_BAR",
  "L_S = L_S{-1} + L_Z - L_Z{-1} + (DLA_CPI - DLA_CPI_RW)/4",
  # --- EUA: servem só para filtrar o histórico e para as expectativas dos agentes.
  # A projeção vem de ARQ_EUA
  "L_GDP_RW_GAP = rho_yrw*L_GDP_RW_GAP{-1} + SHK_L_GDP_RW_GAP",
  "DLA_CPI_RW = rho_pirw*DLA_CPI_RW{-1} + (1-rho_pirw)*pirw_ss + SHK_DLA_CPI_RW",
  "RS_RW = rho_rsrw*RS_RW{-1} + (1-rho_rsrw)*(RR_RW_BAR + DLA_CPI_RW + 0.5*(DLA_CPI_RW - pirw_ss) + 0.5*L_GDP_RW_GAP) + SHK_RS_RW",
  "D4L_CPI_RW = (DLA_CPI_RW + DLA_CPI_RW{-1} + DLA_CPI_RW{-2} + DLA_CPI_RW{-3})/4",
  "RR_RW = RS_RW - D4L_CPI_RW{+4}",
  "RR_RW_BAR = rho_rrrw*RR_RW_BAR{-1} + (1-rho_rrrw)*rrrw_ss + SHK_RR_RW_BAR"
)

# Variáveis observadas no filtro. L_S (PTAX) só entra a partir do último
# trimestre com câmbio real: antes dele seria redundante.
OBSERVAVEIS <- c("L_GDP", "DLA_CPI", "DLA_CPIX", "D4L_CPI_TAR", "D4L_CPI_META", "RS",
                 "L_Z", "L_GDP_RW_GAP", "DLA_CPI_RW", "RS_RW", "PRIM_T", "DIV", "E12",
                 "SPR", "L_POIL", "L_S")

# Séries de resultado: variável do modelo -> nome da coluna no CSV
SAIDAS <- c(
  L_GDP_GAP = "hiato_produto", DLA_GDP = "pib_tri_anualizado", D4L_GDP = "pib_4_trimestres",
  DLA_GDP_BAR = "crescimento_potencial",
  D4L_CPI = "ipca_12m", DLA_CPI = "ipca_tri_anualizado",
  D4L_CPIX = "nucleo_12m", DLA_CPIX = "nucleo_tri_anualizado", DLA_CPIN = "nao_nucleo_tri_anualizado",
  D4L_CPI_TAR = "meta_percebida", D4L_CPI_META = "meta_cmn", E12 = "expectativa_focus_12m",
  RS = "selic", RR = "juro_real", RR_BAR = "juro_neutro", RR_GAP = "hiato_juro_real",
  L_S = "cambio", L_Z = "cambio_real", L_Z_BAR = "cambio_real_equilibrio", L_Z_GAP = "hiato_cambio_real",
  PREM = "premio_risco", MCI = "condicoes_monetarias",
  PRIM_T = "resultado_primario", IMP = "impulso_fiscal", DIV = "divida_bruta",
  SPR = "spread_credito", L_POIL = "brent",
  L_GDP_RW_GAP = "hiato_eua", DLA_CPI_RW = "cpi_eua_tri_anualizado", RS_RW = "fed_funds",
  RR_RW_BAR = "juro_neutro_eua"
)
TAXAS  <- c("DLA_GDP", "D4L_GDP", "DLA_GDP_BAR", "D4L_CPI", "DLA_CPI", "D4L_CPIX", "DLA_CPIX",
            "DLA_CPIN", "D4L_CPI_TAR", "D4L_CPI_META", "E12", "RS", "RR", "RR_BAR", "PREM",
            "DLA_CPI_RW", "RS_RW", "RR_RW_BAR")   # contínua -> % a.a. comum
NIVEIS <- c("L_S", "L_POIL")                 # 100*log -> R$/US$ e US$/barril
REAIS  <- c("L_Z", "L_Z_BAR")                # 100*log -> R$/US$ a preços de PRECOS_DE

GRUPOS <- list(
  "Demanda"                   = "SHK_L_GDP_GAP",
  "Núcleo"                    = "SHK_DLA_CPIX",
  "Alimentos e administrados" = "SHK_DLA_CPIN",
  "Petróleo"                  = "SHK_DLA_POIL",
  "Política monetária"        = "SHK_RS",
  "Câmbio e prêmio de risco"  = c("SHK_L_Z", "SHK_PREM", "SHK_L_Z_BAR", "SHK_DLA_Z_BAR"),
  "Meta percebida"            = "SHK_D4L_CPI_TAR",
  "Meta do CMN"               = "SHK_D4L_CPI_META",
  "EUA"                       = c("SHK_L_GDP_RW_GAP", "SHK_DLA_CPI_RW", "SHK_RS_RW", "SHK_RR_RW_BAR"),
  "Potencial"                 = c("SHK_L_GDP_BAR", "SHK_DLA_GDP_BAR"),
  "Fiscal"                    = c("SHK_PRIM", "SHK_DIV"),
  "Expectativas de mercado"   = "SHK_E12",
  "Crédito"                   = c("SHK_SPR_GAP", "SHK_SPR_BAR")
)
DECOMPOR <- c("D4L_CPI", "D4L_CPIX", "RS", "RR_GAP", "L_GDP_GAP", "L_Z_GAP", "D4L_GDP")

# Metas do CMN, % a.a.; de 2025 em diante, meta contínua de 3%
META_CMN <- c("2004" = 5.5, setNames(rep(4.5, 14), 2005:2018), "2019" = 4.25, "2020" = 4,
              "2021" = 3.75, "2022" = 3.5, "2023" = 3.25)
META_CONTINUA <- 3

# Pesos fixos dos grupos que formam o núcleo (IPCA, ago/26)
PESOS_NUCLEO <- c(industriais = 0.221, servicos = 0.365)


# =============================================================================
# 2. Download dos dados
# =============================================================================

ler_url <- function(url) {
  arq <- tempfile(); on.exit(unlink(arq))
  if (suppressWarnings(download.file(url, arq, quiet = TRUE, mode = "wb")) != 0) stop("falha no download")
  paste(readLines(arq, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

serie <- function(data, valor) {
  d <- data.frame(data = as.Date(data), valor = suppressWarnings(as.numeric(valor)))
  d <- d[!is.na(d$valor), ]
  d[order(d$data), ]
}

# BCB, SGS (séries diárias: no máximo 10 anos por consulta)
sgs <- function(codigo, inicio = "01/01/2000") function() {
  d <- fromJSON(ler_url(sprintf(
    "https://api.bcb.gov.br/dados/serie/bcdata.sgs.%d/dados?formato=json&dataInicial=%s", codigo, inicio)))
  serie(as.Date(d$data, "%d/%m/%Y"), d$valor)
}

# FRED, CSV público
fred <- function(codigo) function() {
  d <- read.csv(text = ler_url(paste0("https://fred.stlouisfed.org/graph/fredgraph.csv?id=", codigo)))
  serie(d[[1]], d[[2]])
}

# IBGE, SIDRA. `freq`: "m" (AAAAMM), "t" (AAAATT) ou "a" (só o 4º tri, com a data do ano)
sidra <- function(consulta, freq, filtro = NULL) function() {
  d <- fromJSON(ler_url(paste0("https://apisidra.ibge.gov.br/values/", consulta)))
  d <- d[-1, ]               # a primeira linha é o cabeçalho
  codigos <- d[grepl("^D.C$", names(d))]
  per <- codigos[[which(vapply(codigos, function(x) all(grepl("^(19|20)[0-9]{4}$", x)), NA))[1]]]
  if (!is.null(filtro)) {      # nome da variável
    ok <- Reduce(`|`, lapply(d[grepl("^D.N$", names(d))], function(x) grepl(filtro, x, ignore.case = TRUE)))
    d <- d[ok, ]; per <- per[ok]
  }
  ano <- substr(per, 1, 4); n <- as.integer(substr(per, 5, 6))
  if (freq == "a") { d <- d[n == 4, ]; ano <- ano[n == 4]; n <- 1 }
  mes <- if (freq == "t") 3 * n - 2 else n
  serie(sprintf("%s-%02d-01", ano, mes), d$V)
}

# BCB, Focus (API Olinda)
focus <- function(recurso, filtro, campos) {
  url <- paste0("https://olinda.bcb.gov.br/olinda/servico/Expectativas/versao/v1/odata/", recurso,
                "?$filter=", URLencode(filtro), "&$select=", campos, "&$format=json&$top=200000")
  fromJSON(ler_url(url))$value
}
focus_anual <- function() {   # IPCA de 3 anos-calendário à frente
  d <- focus("ExpectativasMercadoAnuais", "Indicador eq 'IPCA' and baseCalculo eq 0", "Data,DataReferencia,Mediana")
  d <- d[as.integer(d$DataReferencia) - as.integer(substr(d$Data, 1, 4)) == 3, ]
  serie(d$Data, d$Mediana)
}
focus_12m <- function() {
  d <- focus("ExpectativasMercadoInflacao12Meses",
             "Indicador eq 'IPCA' and Suavizada eq 'S' and baseCalculo eq 0", "Data,Mediana")
  serie(d$Data, d$Mediana)
}

desde_diaria <- paste0("01/01/", as.integer(format(Sys.Date(), "%Y")) - 8)

FONTES <- list(
  pib            = list("BCB SGS 22109, PIB dessazonalizado",                 sgs(22109)),
  pib_sem_ajuste = list("IBGE SIDRA 1620, PIB em volume, sem ajuste sazonal", sidra("t/1620/n1/all/v/583/p/all/c11255/90707", "t")),
  pib_ano        = list("IBGE SIDRA 5932, PIB no ano",                        sidra("t/5932/n1/all/v/6563/p/all/c11255/90707", "a")),
  ipca           = list("BCB SGS 433, IPCA mensal",                           sgs(433)),
  ipca_dessaz    = list("IBGE SIDRA 118, IPCA dessazonalizado",               sidra("t/118/n1/all/v/all/p/all", "m", "mensal")),
  industriais    = list("BCB SGS 27863, IPCA bens industriais",               sgs(27863)),
  servicos       = list("BCB SGS 10844, IPCA serviços",                       sgs(10844)),
  focus_3anos    = list("BCB Focus, IPCA 3 anos à frente (Olinda)",           focus_anual),
  focus_12m      = list("BCB Focus, IPCA 12 meses, suavizada (Olinda)",       focus_12m),
  selic          = list("BCB SGS 4189, Selic efetiva, média mensal",          sgs(4189)),
  selic_meta     = list("BCB SGS 432, meta Selic",                            sgs(432, desde_diaria)),
  ptax           = list("BCB SGS 3698, PTAX venda, média mensal",             sgs(3698)),
  ptax_dia       = list("BCB SGS 1, PTAX venda, diária",                      sgs(1, desde_diaria)),
  primario       = list("BCB SGS 5793, NFSP primária, 12 meses, % do PIB",    sgs(5793)),
  divida         = list("BCB SGS 13762, dívida bruta, % do PIB",              sgs(13762)),
  spread         = list("BCB SGS 20783, spread médio do crédito",             sgs(20783)),
  brent          = list("FRED DCOILBRENTEU (EIA), Brent spot, diário",        fred("DCOILBRENTEU")),
  eua_pib        = list("FRED GDPC1, PIB real dos EUA",                       fred("GDPC1")),
  eua_potencial  = list("FRED GDPPOT (CBO), PIB potencial dos EUA",           fred("GDPPOT")),
  eua_cpi        = list("FRED CPIAUCSL, CPI dos EUA, dessazonalizado",        fred("CPIAUCSL")),
  eua_juro       = list("FRED FEDFUNDS, Fed funds",                           fred("FEDFUNDS"))
)

# Baixa com novas tentativas. Se a fonte falhar, ou vier com menos dados do que
# a cópia em dados/, usa a cópia e avisa.
obter <- function(nome, baixar) {
  arq <- file.path(DIR_DADOS, paste0(nome, ".csv"))
  copia <- if (file.exists(arq)) { d <- read.csv(arq); serie(d$data, d$valor) }
  erro <- NULL
  for (i in 1:3) {
    d <- tryCatch(baixar(), error = function(e) { erro <<- conditionMessage(e); NULL })
    if (!is.null(d) && nrow(d) > 0) break
    d <- NULL
    if (i < 3) Sys.sleep(2 * i)
  }
  if (!is.null(d) && !is.null(copia)) {
    antes <- copia[copia$data >= min(d$data) & copia$data <= Sys.Date(), ]
    if (nrow(antes) && (max(d$data) < max(antes$data) - 7 || nrow(d) < 0.9 * nrow(antes))) {
      erro <- "download incompleto"; d <- NULL
    }
  }
  if (!is.null(d)) {
    write.csv(d, arq, row.names = FALSE)
    return(list(d = d, situacao = "baixada"))
  }
  if (is.null(copia)) stop(nome, ": download falhou e não há cópia em ", DIR_DADOS, "/ (", erro, ")")
  warning(nome, ": usando a cópia local até ", max(copia$data), " (", erro, ")", call. = FALSE, immediate. = TRUE)
  list(d = copia, situacao = "cópia local")
}

message("Baixando ", length(FONTES), " séries...")
baixadas <- Map(function(nome, f) obter(nome, f[[2]]), names(FONTES), FONTES)
bruto <- lapply(baixadas, `[[`, "d")

fontes <- data.frame(
  serie = names(FONTES), fonte = vapply(FONTES, `[[`, "", 1),
  ultimo_dado = vapply(bruto, function(d) format(max(d$data)), ""),
  situacao = vapply(baixadas, `[[`, "", "situacao"))


# =============================================================================
# 3. Base trimestral
# =============================================================================
# Trimestres são inteiros (4 * ano + trimestre - 1); séries trimestrais são
# vetores com o trimestre no nome.

tri_n     <- function(txt) 4L * as.integer(substr(txt, 1, 4)) + as.integer(substr(txt, 6, 6)) - 1L
tri_txt   <- function(n) sprintf("%dQ%d", n %/% 4, n %% 4 + 1)
tri_data  <- function(d) 4L * as.integer(format(d, "%Y")) + (as.integer(format(d, "%m")) - 1L) %/% 3L
mes_data  <- function(d) as.Date(format(d, "%Y-%m-01"))
em        <- function(x, n) unname(x[as.character(n)])       # valor no trimestre n (NA se não houver)
continua  <- function(x) 100 * log1p(x / 100)                # % comum -> contínua

# Série mensal -> trimestral; por padrão, só trimestres com os três meses
trimestral <- function(d, f = mean, completos = TRUE) {
  g <- split(d$valor, tri_data(d$data))
  if (completos) g <- g[lengths(g) == 3]
  vapply(g, f, 0)
}
mensal <- function(d) {
  m <- tapply(d$valor, format(d$data, "%Y-%m-01"), mean)
  serie(names(m), m)
}

# Dessazonalização aditiva: desvio da média móvel 2x12, média por mês do ano nos
# últimos 10 anos
dessazonalizar <- function(d) {
  dev <- d$valor - stats::filter(d$valor, c(0.5, rep(1, 11), 0.5) / 12)
  mes <- as.integer(format(d$data, "%m"))
  ok <- which(!is.na(dev))
  corte <- seq(d$data[max(ok)], by = "-10 years", length.out = 2)[2]
  ok <- ok[d$data[ok] >= corte]
  fator <- tapply(dev[ok], mes[ok], mean)
  d$valor <- d$valor - (fator - mean(fator))[as.character(mes)]
  d
}

# Une duas séries pela data e aplica f
junta <- function(a, b, f) {
  m <- merge(a, b, by = "data")
  serie(m$data, f(m$valor.x, m$valor.y))
}

montar_base <- function(b, fim) {
  n <- tri_n(INICIO):fim
  ini <- n[1]
  ano <- as.character(n %/% 4)
  base <- data.frame(n = n, trimestre = tri_txt(n))

  # Atividade
  pib <- setNames(b$pib$valor, tri_data(b$pib$data))
  base$L_GDP <- 100 * log(em(pib, n) / em(pib, ini))

  # Inflação: IPCA cheio (IBGE) e núcleo (industriais + serviços)
  acumula <- function(x) 400 * log(prod(1 + x / 100))
  base$DLA_CPI <- em(trimestral(b$ipca_dessaz, acumula), n)
  w <- PESOS_NUCLEO / sum(PESOS_NUCLEO)
  nucleo <- junta(b$industriais, b$servicos, function(x, y) w[["industriais"]] * x + w[["servicos"]] * y)
  base$DLA_CPIX <- em(trimestral(dessazonalizar(nucleo), acumula), n)

  # Metas e expectativas. Sem Focus de 3 anos no trimestre, vale a meta do CMN
  cmn <- unname(META_CMN[ano]); cmn[is.na(cmn)] <- META_CONTINUA
  percebida <- em(trimestral(b$focus_3anos, completos = FALSE), n)
  base$D4L_CPI_TAR  <- continua(ifelse(is.na(percebida), cmn, percebida))
  base$D4L_CPI_META <- continua(cmn)
  base$E12 <- continua(em(trimestral(mensal(b$focus_12m)), n))

  # Juros e câmbio. Câmbio real bilateral = PTAX * CPI dos EUA / IPCA
  eua_cpi <- preencher_cpi(b$eua_cpi)
  base$RS <- continua(em(trimestral(b$selic), n))
  p_br <- b$ipca; p_br$valor <- cumprod(1 + p_br$valor / 100)
  z <- trimestral(junta(junta(b$ptax, eua_cpi, `*`), p_br, `/`))
  base$L_Z <- 100 * log(em(z, n) / em(z, ini))
  base$PTAX <- em(trimestral(b$ptax), n)
  base$L_S <- 100 * log(base$PTAX)

  # Fiscal (fim do trimestre) e crédito
  ultimo <- function(x) x[length(x)]
  base$PRIM_T <- -em(trimestral(b$primario, ultimo), n)
  base$DIV <- em(trimestral(b$divida, ultimo), n)
  base$SPR <- em(trimestral(b$spread), n)

  # Externo. Variação do CPI contra o trimestre-calendário anterior: se um dos
  # dois estiver incompleto, fica sem dado
  pus <- setNames(b$eua_pib$valor, tri_data(b$eua_pib$data))
  pot <- setNames(b$eua_potencial$valor, tri_data(b$eua_potencial$data))
  base$L_GDP_RW_GAP <- 100 * log(em(pus, n) / em(pot, n))
  cpi <- trimestral(eua_cpi)
  base$DLA_CPI_RW <- 400 * log(em(cpi, n) / em(cpi, n - 1))
  base$RS_RW <- continua(em(trimestral(b$eua_juro), n))
  base$L_POIL <- 100 * log(em(trimestral(mensal(b$brent)), n))
  base
}

# CPI dos EUA de mês sem divulgação: média dos dois meses anteriores, em nível.
# Só para falha isolada; duas seguidas, ou o mês que ainda não saiu, ficam em branco.
# Mesma regra do FPAS (ADR 0082)
preencher_cpi <- function(d) {
  meses <- seq(min(d$data), max(d$data), by = "month")
  v <- d$valor[match(meses, d$data)]; k <- length(v)
  ant1 <- c(NA, v)[seq_len(k)]; ant2 <- c(NA, NA, v)[seq_len(k)]; prox <- c(v[-1], NA)
  falta <- is.na(v) & !is.na(ant1) & !is.na(ant2) & !is.na(prox)
  v[falta] <- (ant1[falta] + ant2[falta]) / 2
  serie(meses, v)
}

# Repete a última cotação nos dias úteis que faltam até o fim do trimestre q
completar_dias <- function(dia, q = tri_data(max(dia$data))) {
  ate <- max(dia$data)
  fim_tri <- as.Date(sprintf("%d-%02d-01", (q + 1) %/% 4, 3 * ((q + 1) %% 4) + 1)) - 1
  if (ate >= fim_tri) return(dia)
  falta <- seq(ate + 1, fim_tri, by = "day")
  falta <- falta[!format(falta, "%u") %in% c("6", "7")]
  if (!length(falta)) return(dia)
  rbind(dia, data.frame(data = falta, valor = dia$valor[nrow(dia)]))
}

# PTAX mensal com o trimestre em curso completado pela última cotação
completar_ptax <- function(b) {
  prox <- seq(max(b$ptax$data), by = "month", length.out = 2)[2]
  dia <- b$ptax_dia[b$ptax_dia$data >= prox, ]
  if (!nrow(dia)) return(b$ptax)
  rbind(b$ptax, mensal(completar_dias(dia)))
}

# Borda irregular: trimestres depois do último PIB. O que já fechou entra como
# no histórico; Selic, câmbio, Focus e Brent entram com o trimestre em curso.
montar_borda <- function(b, ultimo) {
  fim <- max(tri_data(c(max(b$selic$data), max(b$ptax$data), max(b$focus_12m$data), max(b$focus_3anos$data))))
  if (fim <= ultimo) return(NULL)
  q <- montar_base(b, fim)
  q <- q[q$n > ultimo, ]
  media <- function(d) em(trimestral(d, completos = FALSE), q$n)
  q$L_GDP <- NA_real_
  q$RS <- continua(media(b$selic))
  q$E12 <- continua(media(mensal(b$focus_12m)))
  q$D4L_CPI_TAR <- continua(media(b$focus_3anos))
  q$L_S <- 100 * log(media(completar_ptax(b)))
  q$L_POIL <- 100 * log(media(mensal(completar_dias(b$brent, fim))))
  q
}

ultimo <- max(tri_data(bruto$pib$data))       # último trimestre com PIB
base   <- montar_base(bruto, ultimo)
borda  <- montar_borda(bruto, ultimo)
observado <- rbind(base, borda)
nT <- nrow(base)
nK <- nrow(observado) - nT


# =============================================================================
# 4. Solução: x(t) = c + P x(t-1) + Q e(t)
# =============================================================================

# Lê as equações e monta A x(t+1) + B x(t) + C x(t-1) + D e(t) + k = 0.
# Defasagens e avanços maiores que 1 viram variáveis auxiliares.
montar_sistema <- function(equacoes, p, choques) {
  aux <- character(0)
  referencia <- function(var, k) {
    tipo <- if (k < 0) "LAG" else "LEAD"
    passo <- if (k < 0) "__L" else "__F"
    ant <- var
    for (j in seq_len(abs(k) - 1)) {
      nome <- paste0("AUX_", var, "_", tipo, j)
      aux[[nome]] <<- paste0(nome, " = ", ant, passo)
      ant <- nome
    }
    paste0(ant, passo)
  }
  padrao <- "([A-Z][A-Z0-9_]*)\\{([+-][0-9]+)\\}"
  for (i in seq_along(equacoes)) {
    for (r in unique(regmatches(equacoes[i], gregexpr(padrao, equacoes[i]))[[1]]))
      equacoes[i] <- gsub(r, referencia(sub(padrao, "\\1", r), as.integer(sub(padrao, "\\2", r))),
                          equacoes[i], fixed = TRUE)
  }
  equacoes <- c(equacoes, unname(aux))
  vars <- trimws(sub("=.*", "", equacoes))
  stopifnot(!anyDuplicated(vars))

  n <- length(vars)
  col <- c(paste0(vars, "__F"), vars, paste0(vars, "__L"), choques)
  M <- matrix(0, n, length(col), dimnames = list(vars, col))
  k <- numeric(n)
  for (i in seq_len(n)) {
    # coeficientes de uma equação linear: valor com a variável em 1 menos valor em 0
    expr <- parse(text = sub("=(.*)", "- (\\1)", equacoes[i]))[[1]]
    nomes <- setdiff(all.vars(expr), names(p))
    if (length(fora <- setdiff(nomes, col))) stop("símbolo desconhecido: ", paste(fora, collapse = ", "))
    zero <- setNames(as.list(numeric(length(nomes))), nomes)
    valor <- function(v) eval(expr, c(p, v))
    k[i] <- valor(zero)
    for (v in nomes) M[i, v] <- valor(modifyList(zero, setNames(list(1), v))) - k[i]
    if (abs(valor(lapply(zero, function(x) 2)) - k[i] - 2 * sum(M[i, ])) > 1e-9)
      stop("equação não linear: ", equacoes[i])
  }
  list(vars = vars, k = k, A = M[, 1:n], B = M[, n + 1:n], C = M[, 2 * n + 1:n], D = M[, 3 * n + seq_along(choques)])
}

resolver <- function(s) {
  P <- matrix(0, length(s$vars), length(s$vars))
  for (i in 1:200000) {
    novo <- -solve(s$B + s$A %*% P, s$C)
    dif <- max(abs(novo - P)); P <- novo
    if (dif < 1e-12) break
  }
  if (dif >= 1e-12 || max(abs(s$A %*% P %*% P + s$B %*% P + s$C)) > 1e-8) stop("a solução não convergiu")
  FF <- s$A %*% P + s$B
  # Blanchard-Kahn: raízes de P estáveis e as demais (inversas das de J) explosivas
  raio <- function(m) max(Mod(eigen(m, only.values = TRUE)$values))
  if (raio(P) > 1 + 1e-6) stop("solução explosiva")
  if (raio(-solve(FF, s$A)) >= 1 / (1 + 1e-6)) stop("Blanchard-Kahn: a solução não é única")
  dimnames(P) <- list(s$vars, s$vars)
  list(vars = s$vars, P = P, Q = -solve(FF, s$D), c = drop(-solve(FF + s$A, s$k)))
}

sol <- resolver(montar_sistema(EQUACOES, p, names(CHOQUES)))
vars <- sol$vars


# =============================================================================
# 5. Filtro e suavizador de Kalman
# =============================================================================

pseudo_inversa <- function(m, tol = 1e-10) {
  s <- svd(m); ok <- s$d > tol * s$d[1]
  s$v[, ok, drop = FALSE] %*% (t(s$u[, ok, drop = FALSE]) / s$d[ok])
}

kalman <- function(sol, Y, sigma, var_medida = 1e-4, var_inicial = 1e4) {
  n <- length(sol$vars); nt <- nrow(Y)
  H <- diag(n)[match(colnames(Y), sol$vars), ]
  QQ <- sol$Q %*% (sigma^2 * t(sol$Q))
  x <- numeric(n); V <- diag(n) * var_inicial
  xp <- xf <- matrix(0, nt, n); Vp <- Vf <- vector("list", nt)
  for (t in seq_len(nt)) {
    x <- drop(sol$c + sol$P %*% x)
    V <- sol$P %*% V %*% t(sol$P) + QQ
    xp[t, ] <- x; Vp[[t]] <- V
    ok <- !is.na(Y[t, ])
    if (any(ok)) {
      Ht <- H[ok, , drop = FALSE]; R <- diag(sum(ok)) * var_medida
      K <- t(solve(Ht %*% V %*% t(Ht) + R, Ht %*% V))
      x <- x + drop(K %*% (Y[t, ok] - Ht %*% x))
      G <- diag(n) - K %*% Ht
      V <- G %*% V %*% t(G) + K %*% R %*% t(K)
    }
    V <- (V + t(V)) / 2
    xf[t, ] <- x; Vf[[t]] <- V
  }
  # Suavizador de Rauch-Tung-Striebel
  xs <- xf; Vs <- Vf
  for (t in rev(seq_len(nt - 1))) {
    J <- Vf[[t]] %*% t(sol$P) %*% pseudo_inversa(Vp[[t + 1]])
    xs[t, ] <- xf[t, ] + drop(J %*% (xs[t + 1, ] - xp[t + 1, ]))
    V <- Vf[[t]] + J %*% (Vs[[t + 1]] - Vp[[t + 1]]) %*% t(J)
    Vs[[t]] <- (V + t(V)) / 2
  }
  colnames(xs) <- sol$vars
  list(x = xs, V = Vs)
}

# Premissas. Cada coluna dos arquivos impõe a trajetória de uma variável a partir
# do primeiro trimestre ainda sem dados, pelo choque da própria variável (uma
# surpresa a cada trimestre). Linhas: trimestre ("2027Q1") ou média do ano
# ("2027"); célula vazia não impõe nada. O que falta até o último valor dado é
# preenchido com a trajetória mais suave que respeita os valores.
# Depois do último valor, tudo fica constante (no Brent, o preço real).
# As dos EUA vêm de um arquivo próprio e são obrigatórias. A ordem importa: o Fed funds depende das três
# primeiras, e o Brent, do CPI.
PREMISSAS <- list(
  hiato_eua              = c(var = "L_GDP_RW_GAP", choque = "SHK_L_GDP_RW_GAP"),
  cpi_eua                = c(var = "DLA_CPI_RW",   choque = "SHK_DLA_CPI_RW"),
  juro_neutro_eua        = c(var = "RR_RW_BAR",    choque = "SHK_RR_RW_BAR"),
  fed_funds              = c(var = "RS_RW",        choque = "SHK_RS_RW"),
  brent                  = c(var = "L_POIL",       choque = "SHK_DLA_POIL"),
  crescimento_potencial  = c(var = "DLA_GDP_BAR",  choque = "SHK_DLA_GDP_BAR"),
  cambio_real_equilibrio = c(var = "L_Z_BAR",      choque = "SHK_L_Z_BAR")
)
EUA <- c("hiato_eua", "cpi_eua", "juro_neutro_eua", "fed_funds")

ler_premissas <- function(arq, colunas) {
  if (!file.exists(arq)) return(NULL)
  sep <- if (grepl(";", readLines(arq, n = 1, warn = FALSE, encoding = "UTF-8"))) ";" else ","
  d <- read.csv(arq, sep = sep, dec = if (sep == ";") "," else ".", colClasses = c(periodo = "character"),
                strip.white = TRUE, fileEncoding = "UTF-8-BOM")
  if (!"periodo" %in% names(d) || !all(names(d) %in% c("periodo", colunas)))
    stop(arq, ": as colunas são periodo, ", paste(colunas, collapse = ", "))
  d <- d[!d$periodo %in% c("", NA), ]
  if (!all(grepl("^[0-9]{4}(Q[1-4])?$", d$periodo)) || anyDuplicated(d$periodo))
    stop(arq, ": use períodos como 2027Q1 ou 2027, sem repetir")
  d
}

premissas_eua <- ler_premissas(ARQ_EUA, EUA)
if (is.null(premissas_eua)) stop("falta o arquivo ", ARQ_EUA)
vazias <- EUA[vapply(EUA, function(x) all(is.na(premissas_eua[[x]])), NA)]
if (length(vazias)) stop(ARQ_EUA, ": preencha ", paste(vazias, collapse = ", "))
premissas_br <- ler_premissas(ARQ_PREMISSAS, setdiff(names(PREMISSAS), EUA))

# No trimestre em curso, o valor dos EUA que ainda não saiu também vem de ARQ_EUA
# e entra no filtro como se fosse dado
observado$RR_RW_BAR <- NA_real_
for (nome in EUA) {
  v <- PREMISSAS[[nome]][["var"]]
  x <- premissas_eua[[nome]][match(observado$trimestre, premissas_eua$periodo)]
  usar <- observado$n > ultimo & is.na(observado[[v]]) & !is.na(x)
  observado[[v]][usar] <- if (v %in% TAXAS) continua(x[usar]) else x[usar]
}

Y <- as.matrix(observado[, c(OBSERVAVEIS, "RR_RW_BAR")])
Y[seq_len(max(which(!is.na(Y[, "L_Z"]))) - 1), "L_S"] <- NA
kf <- kalman(sol, Y, CHOQUES)

# Choques implícitos no estado suavizado. L_S é uma identidade sem choque próprio
residuo <- kf$x[-1, ] - rep(sol$c, each = nT + nK - 1) - kf$x[-(nT + nK), ] %*% t(sol$P)
sem_s <- vars != "L_S"
choques <- rbind(0, t(pseudo_inversa(sol$Q[sem_s, ]) %*% t(residuo[, sem_s])))
colnames(choques) <- names(CHOQUES)


# =============================================================================
# 6. Projeção, faixas e decomposição por choques
# =============================================================================
# A projeção parte do último trimestre com PIB, passa pelos choques da borda e
# depois segue sem choques, salvo os que impõem as premissas.

h  <- tri_n(FIM) - ultimo
if (h < max(nK, 4)) stop("FIM (", FIM, ") precisa ficar pelo menos 4 trimestres depois do último PIB")
E  <- rbind(choques, matrix(0, h - nK, length(CHOQUES)))
tt <- tri_txt(base$n[1] + 0:(nT + h - 1))
X  <- rbind(kf$x[1:nT, ], matrix(0, h, length(vars)))

# Câmbio real em R$/US$: PTAX do trimestre-base corrigida pela variação do câmbio real
i_base <- match(PRECOS_DE, base$trimestre)
if (is.na(i_base) || is.na(base$PTAX[i_base])) stop("PRECOS_DE precisa ser um trimestre com PIB divulgado")
desloca_z <- 100 * log(base$PTAX[i_base]) - X[i_base, "L_Z"]
exibir <- function(v, x) if (v %in% NIVEIS) exp(x / 100) else if (v %in% REAIS) exp((x + desloca_z) / 100) else
  if (v %in% TAXAS) 100 * expm1(x / 100) else x
interna <- function(v, x) if (v %in% NIVEIS) 100 * log(x) else if (v %in% REAIS) 100 * log(x) - desloca_z else
  if (v %in% TAXAS) continua(x) else x

# Trajetória trimestral a partir dos valores dados: mínimos quadrados das
# variações trimestrais, sujeito aos valores. `obs`: histórico na mesma unidade
suavizar <- function(periodo, valor, n_obs, obs, nome) {
  if (!is.numeric(valor)) stop("premissa ", nome, ": há valor que não é número")
  anual <- nchar(periodo) == 4
  fim <- ifelse(anual, 4L * as.integer(substr(periodo, 1, 4)) + 3L, tri_n(periodo))
  fora <- fim <= max(n_obs)
  if (any(fora) && !nome %in% EUA)
    warning("premissa ", nome, ": ignorados, já há dados: ", paste(periodo[fora], collapse = ", "), call. = FALSE)
  anual <- anual[!fora]; fim <- fim[!fora]; valor <- valor[!fora]
  if (!length(valor)) return(NULL)
  n <- (max(n_obs) + 1):max(fim); k <- length(n)
  D <- diag(k); if (k > 1) D[cbind(2:k, 1:(k - 1))] <- -1
  partida <- c(obs[length(obs)], numeric(k - 1))
  R <- matrix(0, length(valor), k)
  for (i in seq_along(valor)) {
    tri <- if (anual[i]) fim[i] - 3:0 else fim[i]
    R[i, ] <- (n %in% tri) / length(tri)
    valor[i] <- valor[i] - sum(obs[n_obs %in% tri]) / length(tri)   # trimestres do ano que já têm dados
  }
  if (qr(R)$rank < nrow(R)) stop("premissa ", nome, ": há um ano junto com os seus quatro trimestres")
  K <- rbind(cbind(2 * crossprod(D), t(R)), cbind(R, matrix(0, nrow(R), nrow(R))))
  setNames(solve(K, c(2 * crossprod(D, partida), valor))[1:k], n)
}

n_proj <- base$n[1] + 0:(nT + h - 1)
for (t in nT + seq_len(nK)) X[t, ] <- sol$c + sol$P %*% X[t - 1, ] + sol$Q %*% E[t, ]   # borda

n_obs <- n_proj[1:(nT + nK)]
alvos <- list(); premissas_txt <- character(0)
for (nome in names(PREMISSAS)) {
  v <- PREMISSAS[[nome]][["var"]]
  arq <- if (nome %in% EUA) ARQ_EUA else ARQ_PREMISSAS
  arquivo <- if (nome %in% EUA) premissas_eua else premissas_br
  ok <- if (!is.null(arquivo[[nome]])) !is.na(arquivo[[nome]]) else FALSE
  y <- if (any(ok)) suavizar(arquivo$periodo[ok], arquivo[[nome]][ok], n_obs, exibir(v, X[1:(nT + nK), v]), nome)
  if (!is.null(y)) {
    if (v %in% c(NIVEIS, REAIS) && any(y <= 0)) stop("premissa ", nome, ": a trajetória fica negativa; confira os valores")
    premissas_txt[nome] <- paste0(arq, ", até ", tri_txt(max(as.integer(names(y)))))
  } else if (nome == "brent") {
    cotacao <- bruto$brent[nrow(bruto$brent), ]
    y <- setNames(cotacao$valor, max(n_obs) + 1)
    premissas_txt[nome] <- sprintf("última cotação, US$ %.2f em %s", cotacao$valor, format(cotacao$data, "%d/%m/%Y"))
  } else if (nome %in% EUA) {
    stop(arq, ": ", nome, " não tem valor depois de ", tri_txt(max(n_obs)))
  } else premissas_txt[nome] <- "do modelo"
  if (!is.null(y)) alvos[[nome]] <- setNames(interna(v, y), names(y))
}

for (t in (nT + nK) + seq_len(h - nK)) {
  X[t, ] <- sol$c + sol$P %*% X[t - 1, ] + sol$Q %*% E[t, ]
  for (nome in names(alvos)) {
    v <- PREMISSAS[[nome]][["var"]]; choque <- PREMISSAS[[nome]][["choque"]]
    alvo <- em(alvos[[nome]], n_proj[t])
    # depois do último valor dado, repete-o; no Brent, zera a variação real
    if (is.na(alvo)) { if (nome == "brent") { v <- "DLA_POIL_R"; alvo <- 0 } else alvo <- X[t - 1, v] }
    impacto <- sol$Q[, match(choque, names(CHOQUES))]
    e <- (alvo - X[t, v]) / impacto[match(v, vars)]
    E[t, choque] <- E[t, choque] + e
    X[t, ] <- X[t, ] + impacto * e
  }
}

# Variância do erro de projeção: na borda, a do suavizador
QQ <- sol$Q %*% (CHOQUES^2 * t(sol$Q))
V <- kf$V[[nT]]
dp <- matrix(0, h, length(vars), dimnames = list(NULL, vars))
for (i in 1:h) {
  V <- if (i <= nK) kf$V[[nT + i]] else sol$P %*% V %*% t(sol$P) + QQ
  dp[i, ] <- sqrt(pmax(diag(V), 0))
}

# Condições iniciais + contribuição acumulada de cada grupo de choques
stopifnot(setequal(unlist(GRUPOS), names(CHOQUES)))
propagar <- function(x0, cte, idx) {
  z <- matrix(0, nrow(X), length(vars), dimnames = list(NULL, vars)); z[1, ] <- x0
  for (t in 2:nrow(X)) z[t, ] <- cte + sol$P %*% z[t - 1, ] + sol$Q[, idx, drop = FALSE] %*% E[t, idx]
  z
}
partes <- c(list("Condições iniciais" = propagar(X[1, ], sol$c, integer(0))),
            lapply(GRUPOS, function(g) propagar(0, 0, match(g, names(CHOQUES)))))
erro_dec <- max(abs(Reduce(`+`, partes) - X)[, DECOMPOR])
if (erro_dec > 0.01) warning("a decomposição não soma a trajetória (erro ", signif(erro_dec, 2), ")")


# =============================================================================
# 7. Resultados
# =============================================================================

gravar <- function(d, nome) write.csv(d, file.path(DIR_SAIDA, nome), row.names = FALSE, na = "")

# Trajetórias. No histórico, o câmbio é a PTAX observada
R <- sapply(names(SAIDAS), function(v) exibir(v, X[, v]))
R[1:nT, "L_S"] <- base$PTAX
tipo <- rep(c("historico", "projecao"), c(nT, h))
trimestral_csv <- data.frame(trimestre = tt, tipo = tipo, round(R, 4))
names(trimestral_csv)[-(1:2)] <- SAIDAS

# Faixas de probabilidade da projeção
faixas_csv <- do.call(rbind, lapply(names(SAIDAS), function(v) {
  d <- data.frame(trimestre = tt[nT + 1:h], variavel = SAIDAS[[v]], central = round(R[nT + 1:h, v], 4))
  for (f in FAIXAS) {
    z <- qnorm(0.5 + f / 200)
    d[[paste0("inf_", f)]] <- round(exibir(v, X[nT + 1:h, v] - z * dp[, v]), 4)
    d[[paste0("sup_", f)]] <- round(exibir(v, X[nT + 1:h, v] + z * dp[, v]), 4)
  }
  d
}))

# Decomposição, em taxas contínuas (próximas de p.p.)
desde <- which(tt == DECOMPOR_DESDE)
decomposicao_csv <- do.call(rbind, lapply(DECOMPOR, function(v) do.call(rbind, lapply(names(partes), function(g)
  data.frame(trimestre = tt, tipo = tipo, variavel = SAIDAS[[v]], componente = g,
             contribuicao = round(partes[[g]][, v], 4))[desde:length(tt), ]))))

# Tabela anual nas definições do Focus. O que já se conhece entra no lugar da estimativa.
ano_t <- as.integer(substr(tt, 1, 4)); tri_t <- as.integer(substr(tt, 6, 6))

# PIB do ano, conceito do IBGE: encadeia a série sem ajuste sazonal pela variação
# em 4 trimestres da dessazonalizada, com o dia a mais dos anos bissextos
nsa <- setNames(bruto$pib_sem_ajuste$valor, tri_data(bruto$pib_sem_ajuste$data))
dsa <- setNames(bruto$pib$valor, tri_data(bruto$pib$data))
nq <- as.integer(names(nsa)); nq <- nq[nq >= tri_n("1999Q1") & nq <= ultimo]
dia_a_mais <- function(n) (n %% 4 == 0) * (((n %/% 4) %% 4 == 0) - ((n %/% 4) %% 4 == 1))
dif <- 100 * (log(em(nsa, nq) / em(nsa, nq - 4)) - log(em(dsa, nq) / em(dsa, nq - 4)))
bissexto <- sum(dif * dia_a_mais(nq), na.rm = TRUE) / sum(dia_a_mais(nq)[!is.na(dif)]^2)
n_t <- tri_n(tt)
pib_nivel <- ifelse(n_t <= ultimo, em(nsa, n_t), NA)
for (t in which(is.na(pib_nivel) & n_t > ultimo))
  pib_nivel[t] <- pib_nivel[t - 4] * exp((X[t, "L_GDP"] - X[t - 4, "L_GDP"] + bissexto * dia_a_mais(n_t[t])) / 100)

no_ano <- function(x, a, t = 1:4) unname(x[ano_t == a & tri_t %in% t])
conhecido <- function(d, ok) setNames(d$valor[ok], format(d$data[ok], "%Y"))
pib_ibge <- conhecido(bruto$pib_ano, TRUE)
meta_fim <- conhecido(bruto$selic_meta, format(bruto$selic_meta$data, "%m-%d") == "12-31")
# PTAX média de dezembro; no mês em curso, os dias que faltam repetem a última cotação
dez <- mensal(bruto$ptax_dia)
completa <- completar_ptax(bruto)
em_curso <- completa[completa$data > max(bruto$ptax$data) & completa$data <= max(mes_data(bruto$ptax_dia$data)), ]
dez <- rbind(dez[!dez$data %in% em_curso$data, ], em_curso)
ptax_dez <- conhecido(dez, format(dez$data, "%m") == "12")
ou <- function(sabido, a, estimativa) if (as.character(a) %in% names(sabido)) sabido[[as.character(a)]] else estimativa

anual_csv <- do.call(rbind, lapply((min(ano_t) + 1):max(ano_t), function(a) {
  if (sum(ano_t == a) < 4) return(NULL)
  s <- no_ano(R[, "RS"], a); f <- no_ano(R[, "L_S"], a)
  data.frame(
    ano = a, tipo = if (tri_n(paste0(a, "Q4")) <= ultimo) "historico" else "projecao",
    pib = round(ou(pib_ibge, a, 100 * (sum(no_ano(pib_nivel, a)) / sum(no_ano(pib_nivel, a - 1)) - 1)), 2),
    ipca = round(no_ano(R[, "D4L_CPI"], a, 4), 2),
    # meta no fim do ano: 4º tri + metade da última variação + diferença média entre meta e efetiva
    selic_fim = round(ou(meta_fim, a, s[4] + 0.5 * (s[4] - s[3]) + 0.11), 2),
    # média de dezembro: 4º tri + um terço da última variação
    cambio_dez = round(ou(ptax_dez, a, f[4] + (f[4] - f[3]) / 3), 3),
    selic_media = round(mean(s), 2), cambio_medio = round(mean(f), 3),
    hiato_medio = round(mean(no_ano(R[, "L_GDP_GAP"], a)), 2))
}))

base_csv <- observado[, c("trimestre", setdiff(OBSERVAVEIS, "L_S"), "L_S", "PTAX")]
base_csv[-1] <- round(base_csv[-1], 6)

gravar(trimestral_csv, "projecao_trimestral.csv")
gravar(anual_csv, "projecao_anual.csv")
gravar(faixas_csv, "faixas.csv")
gravar(decomposicao_csv, "decomposicao.csv")
gravar(base_csv, "base_modelo.csv")
fontes <- rbind(fontes, data.frame(serie = paste0("premissa_", names(premissas_txt)), fonte = premissas_txt, ultimo_dado = "", situacao = "premissa"))
gravar(fontes, "fontes.csv")


# =============================================================================
# 8. Gráfico e resumo no console
# =============================================================================

AZUL <- "#257de0"; LARANJA <- "#f47230"; TINTA <- "#191919"; APOIO <- "#666666"; GRADE <- "#e7e7e7"

painel <- function(v, titulo, ref = NULL, nome_ref = NULL, nome = NULL, anos = 8, zero = FALSE) {
  i <- which(n_t > ultimo - 4 * anos)
  x <- n_t[i] / 4
  proj <- which(tipo == "projecao"); xp <- c(ultimo, n_t[proj]) / 4
  lim <- function(z) exibir(v, c(X[nT, v], X[proj, v] + z * dp[, v]))
  z <- qnorm(0.5 + sort(FAIXAS, decreasing = TRUE) / 200)
  y <- R[i, v]; yr <- if (!is.null(ref)) R[i, ref]
  plot(x, y, type = "n", ylim = range(y, yr, lim(-z[1]), lim(z[1]), if (zero) 0, na.rm = TRUE),
       axes = FALSE, xlab = "", ylab = "")
  abline(h = axTicks(2), col = GRADE, lwd = 0.8)
  if (zero) abline(h = 0, col = APOIO, lwd = 0.8)
  for (k in seq_along(z))
    polygon(c(xp, rev(xp)), c(lim(-z[k]), rev(lim(z[k]))), col = adjustcolor(AZUL, 0.16), border = NA)
  if (!is.null(ref)) lines(x, yr, col = LARANJA, lwd = 2)
  lines(x, y, col = AZUL, lwd = 2)
  abline(v = ultimo / 4, col = APOIO, lty = 3)
  axis(1, at = pretty(x), lwd = 0, col.axis = APOIO, padj = -0.8)
  axis(2, las = 1, lwd = 0, col.axis = APOIO, hadj = 0.7)
  title(titulo, adj = 0, line = if (is.null(ref)) 0.8 else 2.2, col.main = TINTA, cex.main = 1.15)
  if (!is.null(ref)) legend("topleft", c(nome, nome_ref), col = c(AZUL, LARANJA), lwd = 2, horiz = TRUE, bty = "n",
                            inset = c(-0.02, -0.12), xpd = NA, text.col = APOIO, seg.len = 1.2)
}

png(file.path(DIR_SAIDA, "painel.png"), width = 2000, height = 1700, res = 170)
par(mfrow = c(3, 2), mar = c(2.2, 3, 3.9, 1), oma = c(2.2, 0, 2.6, 0), bg = "white")
painel("D4L_CPI", "IPCA, 12 meses (%)", "D4L_CPI_META", "meta do CMN", "IPCA")
painel("RS", "Selic, média do trimestre (% a.a.)")
painel("D4L_GDP", "PIB, variação em 4 trimestres (%)", zero = TRUE)
painel("L_GDP_GAP", "Hiato do produto (%)", zero = TRUE)
painel("L_S", "Câmbio, média do trimestre (R$/US$)")
painel("RR", "Juro real (% a.a.)", "RR_BAR", "neutro", "ex ante")
mtext("QPM Brasil: cenário base", outer = TRUE, adj = 0.01, line = 0.8, font = 2, cex = 1.1, col = TINTA)
mtext(sprintf("Projeção a partir de %s (linha pontilhada: último PIB). Faixas de %s%%. Dados até %s.",
              tri_txt(ultimo + 1), paste(FAIXAS, collapse = "% e "), format(Sys.Date(), "%d/%m/%Y")),
      side = 1, outer = TRUE, adj = 0.01, line = 0.8, cex = 0.7, col = APOIO)
invisible(dev.off())

cat("\nQPM Brasil, cenário base. Último PIB: ", tri_txt(ultimo), "\n\n", sep = "")
options(width = 120)
print(anual_csv[anual_csv$ano >= ultimo %/% 4 - 1, ], row.names = FALSE)
cat("\nHiato em ", tri_txt(ultimo), ": ", format(round(R[nT, "L_GDP_GAP"], 2)), "%; juro neutro: ",
    format(round(R[nT, "RR_BAR"], 2)), "% a.a.\nPremissas:\n", paste0("  ", names(premissas_txt), ": ", premissas_txt, "\n"), "Resultados em ", DIR_SAIDA, "/\n", sep = "")
