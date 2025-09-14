install.packages(c("quantmod", "PerformanceAnalytics", "BatchGetSymbols", "dplyr", "tibble"))

library(quantmod)
library(PerformanceAnalytics)
library(BatchGetSymbols)
library(dplyr)
library(tibble)
library(quadprog)

##############################
# 1. CONFIGURAÇÃO DO PERÍODO
##############################

start_date <- as.Date("2016-01-01")
end_date <- Sys.Date()


##############################
# 2. LISTA DE AÇÕES DO S&P 500
##############################

cat("Obtendo a lista de constituintes do S&P 500...\n")
sp500_constituents <- GetSP500Stocks()
tickers <- sp500_constituents$Tickers
cat(paste("Total de", length(tickers), "ações no S&P 500.\n"))


##################################################
# 3. DADOS HISTÓRICOS DO ÍNDICE E DAS AÇÕES
##################################################

# Baixar preços ajustados do índice S&P 500
cat("Baixando dados históricos para o S&P 500 (^GSPC)...\n")
getSymbols("^GSPC", from = start_date, to = end_date, auto.assign = TRUE)
sp500_prices <- GSPC$GSPC.Adjusted

# Baixar dados históricos das ações com BatchGetSymbols
cat("Baixando dados históricos para as ações do S&P 500 (isso pode demorar)...\n")
df_prices_raw <- BatchGetSymbols(
  tickers = tickers,
  first.date = start_date,
  last.date = end_date,
  cache.folder = file.path(tempdir(), 'BGS_Cache') # cache local
)

# Organiza os preços ajustados em formato largo
stock_prices_df <- df_prices_raw$df.tickers %>%
  select(ref.date, ticker, price.adjusted) %>%
  tidyr::pivot_wider(names_from = ticker, values_from = price.adjusted)


##############################################
# 4. CÁLCULO DOS RETORNOS MENSAIS
##############################################

# Converte para objeto xts usando datas
prices_xts <- xts::xts(stock_prices_df[,-1], order.by = stock_prices_df$ref.date)

# Inicializa lista para armazenar preços mensais
monthly_prices_list <- lapply(colnames(prices_xts), function(ticker) {
  x <- prices_xts[, ticker]
  colnames(x) <- "Adjusted"
  monthly <- to.monthly(x, indexAt = "lastof", drop.time = TRUE)
  Cl(monthly)  # pega o preço de fechamento
})

# Junta os preços mensais em um xts multivariado
monthly_prices_xts <- do.call(merge, monthly_prices_list)
colnames(monthly_prices_xts) <- colnames(prices_xts)

# Preço mensal do índice
monthly_sp500_prices <- to.monthly(sp500_prices, indexAt = "lastof", drop.time = TRUE)
monthly_sp500_prices <- Cl(monthly_sp500_prices)

# Retornos mensais
monthly_returns_xts <- na.omit(Return.calculate(monthly_prices_xts, method = "log"))
monthly_market_returns <- na.omit(Return.calculate(monthly_sp500_prices, method = "log"))


##############################################
# 5. CÁLCULO DOS BETAS (CAPM com retornos mensais)
##############################################

# Taxa livre de risco anual e mensal
Rf_anual <- 0.0425
Rf_mensal <- (1 + Rf_anual)^(1/12) - 1

# Alinha as datas entre ações e índice
common_dates <- index(monthly_returns_xts)[index(monthly_returns_xts) %in% index(monthly_market_returns)]
retornos_acoes <- monthly_returns_xts[common_dates]
retorno_mercado <- monthly_market_returns[common_dates]

# Cálculo do excesso de retorno
excesso_acoes <- retornos_acoes - Rf_mensal
excesso_mercado <- retorno_mercado - Rf_mensal

# Vetor de excesso de retorno do mercado
Rm <- coredata(excesso_mercado)

# Calcula beta para cada ação
betas <- sapply(colnames(excesso_acoes), function(ticker) {
  Ri <- coredata(excesso_acoes[, ticker])
  cov(Ri, Rm, use = "complete.obs") / var(Rm, na.rm = TRUE)
})

# Cria xts com betas (1 linha com colunas = tickers)
data_final <- tail(index(excesso_mercado), 1)
betas_xts <- xts::xts(t(betas), order.by = data_final)

top10_betas <- sort(betas, decreasing = TRUE)[1:10]
print(top10_betas)


##############################################
# 6. CÁLCULO DO RETORNO ESPERADO PELO CAPM
##############################################

# Retorno esperado do mercado (anualizado)
Rm_anual <- 0.0925

# Cálculo do retorno esperado anual de cada ação
expected_returns <- Rf_anual + betas * (Rm_anual - Rf_anual)

# Tabela final com resultados
tabela_retornos <- data.frame(
  ticker = names(expected_returns),
  retorno_esperado_anual = expected_returns
)

top10_retornos <- tabela_retornos %>%
  arrange(desc(retorno_esperado_anual)) %>%
  slice_head(n = 10)

print(top10_retornos)

##############################################
# 7. INDICE DE SHARPE
##############################################

# Calcula a volatilidade anualizada de cada ação (desvio padrão mensal * sqrt(12))
vol_anual <- apply(monthly_returns_xts, 2, sd, na.rm = TRUE) * sqrt(12)

# Calcula índice de Sharpe anual de cada ação
sharpe_ratios <- (expected_returns - Rf_anual) / vol_anual

# Tabela com resultados
tabela_sharpe <- data.frame(
  ticker = names(sharpe_ratios),
  sharpe = sharpe_ratios
) %>%
  arrange(desc(sharpe))  # ordena do maior para o menor

# Top 10 ações com maior índice de Sharpe
top10_sharpe <- tabela_sharpe %>% slice_head(n = 10)
print(top10_sharpe)

##############################################
# 8. CÁLCULO DO RETORNO ACUMULADO E ALFA DO CAPM
##############################################

# Preço inicial e final de cada ação
precos_iniciais <- stock_prices_df %>%
  slice(1) %>%
  select(-ref.date) %>%
  unlist(use.names = TRUE)

precos_finais <- stock_prices_df %>%
  slice_tail(n = 1) %>%
  select(-ref.date) %>%
  unlist(use.names = TRUE)

# Retorno acumulado de cada ação
retorno_acumulado <- precos_finais / precos_iniciais - 1

# Retorno anualizado
retorno_anualizado <- (1 + retorno_acumulado)^(1 / 10) - 1

# Cálculo do alpha do CAPM
alpha_capm <- retorno_anualizado - expected_returns

# Tabela final com alpha
tabela_alphas <- data.frame(
  ticker = names(alpha_capm),
  alpha_capm = alpha_capm
)

# Top 10 alphas
top10_alphas <- tabela_alphas %>%
  arrange(desc(alpha_capm)) %>%
  slice_head(n = 10)

print(top10_alphas)

##############################################
# 9. COMBINAÇÃO COM MIN-MAX NORMALIZATION DE SHARPE E ALFA
##############################################

# Remove NAs para garantir comparabilidade
valid_tickers <- intersect(
  names(sharpe_ratios[!is.na(sharpe_ratios)]),
  names(alpha_capm[!is.na(alpha_capm)])
)

# Cria data frame com Sharpe e Alpha apenas para tickers válidos
df_scores <- data.frame(
  ticker = valid_tickers,
  sharpe = sharpe_ratios[valid_tickers],
  alpha = alpha_capm[valid_tickers]
)

# Min-Max normalization
min_max_norm <- function(x) {
  (x - min(x)) / (max(x) - min(x))
}

df_scores$sharpe_norm <- min_max_norm(df_scores$sharpe)
df_scores$alpha_norm  <- min_max_norm(df_scores$alpha)

# Score combinado com pesos iguais
df_scores$score_combinado <- rowMeans(df_scores[, c("sharpe_norm", "alpha_norm")])

# Top 10 ações com maior score combinado
top10_combinado <- df_scores %>%
  arrange(desc(score_combinado)) %>%
  slice_head(n = 10)

print(top10_combinado)

# Top 20 ações com maior score combinado
top20_combinado <- df_scores %>%
  arrange(desc(score_combinado)) %>%
  slice_head(n = 20)

print(top20_combinado)

# Critério usado para escolher carteira: score_combinado > 0.67

Carteira = top20_combinado %>% 
  filter(score_combinado > 0.67)

##################################################
# 10. Fronteira eficiente de Markowitz (Alocação de pesos)
##################################################

### Restrições: Sem venda a descoberto e Pesos somam 1

# Tickers e retornos esperados válidos
tickers <- Carteira$ticker
tickers_validos <- intersect(tickers, names(expected_returns))
retornos_carteira <- monthly_returns_xts[, tickers_validos]
retornos_carteira <- retornos_carteira[, colSums(is.na(retornos_carteira)) == 0]
tickers_final <- colnames(retornos_carteira)

# Vetores e matriz
mu <- expected_returns[tickers_final]
Sigma <- cov(retornos_carteira)
n <- length(mu)

# Sequência de retornos-alvo
retorno_min <- min(mu)
retorno_max <- max(mu)
retornos_alvo <- seq(retorno_min, retorno_max, length.out = 50)

# Inicializa listas
retornos_ef <- c()
riscos_ef <- c()
sharpes_ef <- c()
pesos_ef <- list()

for (r_target in retornos_alvo) {
  
  # Restrições
  A_eq <- matrix(1, nrow = 1, ncol = n)
  b_eq <- 1
  
  A_min <- diag(n)
  b_min <- rep(0, n)
  
  A_ret <- matrix(mu, nrow = 1)
  b_ret <- r_target
  
  Amat <- t(rbind(A_eq, A_min, A_ret))
  bvec <- c(b_eq, b_min, b_ret)
  meq <- 1
  
  # Otimização
  result <- tryCatch({
    solve.QP(2 * Sigma, dvec = rep(0, n), Amat = Amat, bvec = bvec, meq = meq)
  }, error = function(e) NULL)
  
  if (!is.null(result)) {
    w <- result$solution
    retorno_p <- sum(w * mu)
    risco_p <- sqrt(t(w) %*% Sigma %*% w)
    sharpe_p <- (retorno_p - Rf_anual) / risco_p
    
    retornos_ef <- c(retornos_ef, retorno_p)
    riscos_ef <- c(riscos_ef, risco_p)
    sharpes_ef <- c(sharpes_ef, sharpe_p)
    pesos_ef[[length(pesos_ef) + 1]] <- w
  }
}

# Plot da fronteira eficiente
plot(riscos_ef, retornos_ef, type = "l", lwd = 2, col = "blue",
     xlab = "Volatilidade Anual (Risco)",
     ylab = "Retorno Esperado Anual",
     main = "Fronteira Eficiente (Markowitz)")
grid()

##################################################
# 11. Carteira simulada na fronteira (retorno alvo de 10%)
##################################################

retorno_target <- 0.10

# Restrições
A_eq <- matrix(1, nrow = 1, ncol = n)
b_eq <- 1
A_min <- diag(n)
b_min <- rep(0, n)
A_ret <- matrix(mu, nrow = 1)
b_ret <- retorno_target

Amat <- t(rbind(A_eq, A_min, A_ret))
bvec <- c(b_eq, b_min, b_ret)
meq <- 1

sol_fronteira <- solve.QP(2 * Sigma, dvec = rep(0, n), Amat, bvec, meq = meq)

pesos_fronteira <- sol_fronteira$solution
names(pesos_fronteira) <- tickers_final

retorno_fronteira <- sum(pesos_fronteira * mu)
risco_fronteira <- sqrt(t(pesos_fronteira) %*% Sigma %*% pesos_fronteira)
sharpe_fronteira <- (retorno_fronteira - Rf_anual) / risco_fronteira

cat("\n--- Carteira Simulada (R alvo = 10%) ---\n")
cat("Retorno esperado:", round(retorno_fronteira * 100, 2), "%\n")
cat("Volatilidade:", round(risco_fronteira * 100, 2), "%\n")
cat("Sharpe:", round(sharpe_fronteira, 3), "\n")

barplot(pesos_fronteira,
        main = paste("Carteira Simulada na Fronteira (Retorno =", round(retorno_target * 100), "%)"),
        las = 2,
        col = "darkgreen",
        ylim = c(0, max(pesos_fronteira) * 1.1))

##################################################
# 12. Carteira 1: Restrições de peso mínimo 5%, máximo 12% (fora da fronteira)
##################################################

# Restrições
A_eq <- matrix(1, nrow = 1, ncol = n)
b_eq <- 1
A_ineq_min <- diag(n)
b_ineq_min <- rep(0.05, n)
A_ineq_max <- -diag(n)
b_ineq_max <- -rep(0.12, n)

Amat <- t(rbind(A_eq, A_ineq_min, A_ineq_max))
bvec <- c(b_eq, b_ineq_min, b_ineq_max)
meq <- 1

sol1 <- solve.QP(2 * Sigma, dvec = rep(0, n), Amat, bvec, meq = meq)
pesos_1 <- sol1$solution
names(pesos_1) <- tickers_final

retorno_1 <- sum(pesos_1 * mu)
risco_1 <- sqrt(t(pesos_1) %*% Sigma %*% pesos_1)
sharpe_1 <- (retorno_1 - Rf_anual) / risco_1

cat("\n--- Carteira 1 (5% ≤ w ≤ 12%) ---\n")
cat("Retorno esperado:", round(retorno_1 * 100, 2), "%\n")
cat("Volatilidade:", round(risco_1 * 100, 2), "%\n")
cat("Sharpe:", round(sharpe_1, 3), "\n")

barplot(pesos_1, main = "Carteira 1 - Peso entre 5% e 12%", las = 2, col = "skyblue")

##################################################
# 13. Carteira 2: retorno mínimo de 12%
##################################################

retorno_minimo <- 0.12

A_eq <- matrix(1, nrow = 1, ncol = n)
b_eq <- 1
A_min <- diag(n)
b_min <- rep(0, n)
A_ret <- matrix(mu, nrow = 1)
b_ret <- retorno_minimo

Amat <- t(rbind(A_eq, A_min, A_ret))
bvec <- c(b_eq, b_min, b_ret)
meq <- 1

sol2 <- solve.QP(2 * Sigma, dvec = rep(0, n), Amat, bvec, meq = meq)
pesos_2 <- sol2$solution
names(pesos_2) <- tickers_final

retorno_2 <- sum(pesos_2 * mu)
risco_2 <- sqrt(t(pesos_2) %*% Sigma %*% pesos_2)
sharpe_2 <- (retorno_2 - Rf_anual) / risco_2

cat("\n--- Carteira 2 (Retorno ≥ 12%) ---\n")
cat("Retorno esperado:", round(retorno_2 * 100, 2), "%\n")
cat("Volatilidade:", round(risco_2 * 100, 2), "%\n")
cat("Sharpe:", round(sharpe_2, 3), "\n")

barplot(pesos_2,
        main = "Carteira 2 - Peso Otimizado (Rmín 12%)",
        las = 2,
        col = "lightgreen",
        ylim = c(0, max(pesos_2) * 1.1))

##################################################
# 14. Carteira Tangente (Máximo de Sharpe)
##################################################

# Identifica o índice da carteira com maior Sharpe na fronteira
idx_max_sharpe <- which.max(sharpes_ef)
retorno_max_sharpe <- retornos_ef[idx_max_sharpe]
risco_max_sharpe <- riscos_ef[idx_max_sharpe]
pesos_max_sharpe <- pesos_ef[[idx_max_sharpe]]
sharpe_max <- sharpes_ef[idx_max_sharpe]

# Imprime os resultados
cat("\n--- Carteira com Maior Sharpe na Fronteira ---\n")
cat("Retorno esperado:", round(retorno_max_sharpe * 100, 2), "%\n")
cat("Volatilidade:", round(risco_max_sharpe * 100, 2), "%\n")
cat("Sharpe:", round(sharpe_max, 3), "\n")

##################################################
# 14. Fronteira Eficiente
##################################################

# Plot da fronteira eficiente
plot(riscos_ef, retornos_ef, type = "l", lwd = 2, col = "blue",
     xlab = "Volatilidade Anual (Risco)",
     ylab = "Retorno Esperado Anual",
     main = "Fronteira Eficiente (Markowitz)")
grid()

# Adiciona todos os pontos em um único gráfico
points(risco_fronteira, retorno_fronteira, col = "darkgreen", pch = 19, cex = 1.4)
points(risco_1, retorno_1, col = "skyblue", pch = 19, cex = 1.4)
points(risco_2, retorno_2, col = "lightgreen", pch = 19, cex = 1.4)
points(risco_max_sharpe, retorno_max_sharpe, col = "red", pch = 19, cex = 1.6)

# Linha de Mercado de Capitais (CML)
cml_x <- seq(0, max(riscos_ef), length.out = 100)
cml_y <- Rf_anual + sharpe_max * cml_x
lines(cml_x, cml_y, col = "black", lty = 2, lwd = 2)

# Legenda organizada
legend("bottomright",
       legend = c("Fronteira eficiente", 
                  "Carteira simulada (R=10%)",
                  "Carteira 1 (restrição peso)",
                  "Carteira 2 (retorno ≥ 12%)",
                  "Máx. Sharpe (Carteira Tangente)",
                  "Linha de Mercado de Capitais (CML)"),
       col = c("blue", "darkgreen", "skyblue", "lightgreen", "red", "black"),
       pch = c(NA, 19, 19, 19, 19, NA),
       lwd = c(2, NA, NA, NA, NA, 2),
       lty = c(1, NA, NA, NA, NA, 2),
       pt.cex = c(NA, 1.4, 1.4, 1.4, 1.6, NA),
       bty = "n")


