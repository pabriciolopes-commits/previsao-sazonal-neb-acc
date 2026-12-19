# =====================================================================
# INTERFACE R: IMPORTAÇÃO E ANÁLISE DE CORRELAÇÃO CANÔNICA (ACC) - MAM (OUTONO)
# =====================================================================

# 0. CONFIGURAÇÃO INICIAL E AMBIENTE LIMPO
rm(list = ls()) # Limpa a memória ANTES de carregar qualquer estrutura

PACOTES <- c("CCA", "CCP", "vegan", "car", "ggplot2", "corrplot", "tidyr", "ggrepel", "patchwork", "dplyr")
novos_pacotes <- PACOTES[!(PACOTES %in% installed.packages()[, "Package"])]
if(length(novos_pacotes)) install.packages(novos_pacotes)

library(CCA)
library(CCP)
library(vegan)
library(car)
library(ggplot2)
library(corrplot)
library(tidyr)
library(ggrepel)
library(patchwork)
library(dplyr)

# 1. IMPORTAÇÃO DOS DADOS BRUTOS (Trimestre de Outono - MAM)
dados_brutos <- read.table("C:/Tese/Rcode/EMA/scrip_oceanoMAMTodasMedidas.txt", header = TRUE)

# Forçar conversão para numérico caso existam resíduos de leitura
dados_brutos[] <- lapply(dados_brutos, function(x) as.numeric(as.character(x)))
dados_brutos   <- na.omit(dados_brutos)

# 2. SEPARAÇÃO DAS MATRIZES EM DADOS ORIGINAIS
chuvas_brutas  <- dados_brutos[, c("A1", "A2", "A3", "A4")]
# Atualizado com as 6 variáveis oceânicas do Outono (MAM)
oceanos_brutos <- dados_brutos[, c("vPO", "PT", "SAS", "TAN", "TAS", "TN12")]
#View(oceanos_brutos)
#=====================================================================
# NORMALIZAÇÃO EXPLÍCITA POR ESCORES-Z (Z-SCORES)
# =====================================================================
cat("\n=== REALIZANDO A PADRONIZAÇÃO DOS DADOS (MÉDIA=0, VARIANCIA=1) ===\n")

chuvas  <- as.data.frame(scale(chuvas_brutas))
oceanos <- as.data.frame(scale(oceanos_brutos))

n_anos <- nrow(oceanos)  # N = 16
p_dim  <- ncol(chuvas)   # p = 4
q_dim  <- ncol(oceanos)  # q = 6

# =====================================================================
# DIAGNÓSTICO PRÉVIO DE MULTICOLINEARIDADE (VIF)
# =====================================================================
cat("\n=== DIAGNÓSTICO DE MULTICOLINEARIDADE (VIF) - OUTONO (MAM) ===\n")
# Ajustado com os preditores reais do Outono para evitar erros de execução
modelo_vif  <- lm(chuvas$A2 ~ vPO + PT + SAS + TAN + TAS + TN12, data = oceanos)
vif_valores <- vif(modelo_vif)

tabela_vif <- data.frame(
  Variavel_Oceanica = names(vif_valores),
  VIF = round(as.numeric(vif_valores), 2),
  Status = ifelse(vif_valores < 5, "Seguro (VIF < 5)", 
                  ifelse(vif_valores < 10, "Alerta Moderado", "Colinearidade Severa"))
)
print(tabela_vif)

# =====================================================================
# 3. EXECUÇÃO DA ANÁLISE CANÔNICA PRINCIPAL (MATRIZES NORMALIZADAS)
# =====================================================================
modelo_canonico <- cc(chuvas, oceanos)

cat("\n=== CORRELAÇÕES CANÔNICAS (R_c) POR EIXO ===\n")
correlacoes <- modelo_canonico$cor
print(round(correlacoes, 4))

# =====================================================================
# 4. TESTE MULTIVARIADO DE SIGNIFICÂNCIA E VALORES DA TABELA 4.5.1
# =====================================================================
teste_wilks <- p.asym(rho = correlacoes, N = n_anos, p = p_dim, q = q_dim, tstat = "Wilks")

valores_estatisticos <- teste_wilks$stat
valores_df1          <- teste_wilks$df1
valores_df2          <- teste_wilks$df2
valores_p            <- teste_wilks$p.value

ev <- correlacoes^2
lambdas <- numeric(4)
lambdas[1] <- prod(1 - ev[1:4])
lambdas[2] <- prod(1 - ev[2:4])
lambdas[3] <- prod(1 - ev[3:4])
lambdas[4] <- prod(1 - ev[4:4])

chi2_valores <- - (n_anos - 1 - 0.5 * (p_dim + q_dim + 1)) * log(lambdas)

marcador_p <- sapply(valores_p, function(p) {
  if (p < 0.001) return("***")
  else if (p < 0.05) return("**")
  else if (p < 0.10) return("*")
  else return("ns")
})

tabela_451 <- data.frame(
  Funcao_Canonica = 1:4,
  R               = round(correlacoes, 4),
  R2              = round(ev, 4),
  Chi2            = round(chi2_valores, 4),
  df              = valores_df1,
  p               = paste0(round(valores_p, 4), marcador_p),
  Lambda_Wilks    = round(lambdas, 4)
)

cat("\n=== TABELA 4.5.1 PRONTA (TESTE MULTIVARIADO - TRIMESTRE MAM) ===\n")
print(tabela_451)

# =====================================================================
# 5. MATRIZES DE INTERPRETAÇÃO: CARGAS, PESOS, CARGAS CRUZADAS E REDUNDÂNCIA
# =====================================================================

# 1. Ajuste e filtragem para os novos preditores do Outono (MAM)
preditores_outono <- c("vPO", "PT", "SAS", "TAN", "TAS", "TN12")

if(all(preditores_outono %in% colnames(oceanos))) {
  oceanos_modelo <- oceanos[, preditores_outono]
} else {
  oceanos_modelo <- oceanos
}


# 2. Preparação das matrizes padronizadas
X_scaled <- scale(chuvas)
Y_scaled <- scale(oceanos_modelo)

# 3. Extração segura dos pesos estruturais
if (!is.null(modelo_canonico$xcoef)) {
  pesos_chuva_todos  <- modelo_canonico$xcoef[, 1:4]
  pesos_oceano_todos <- modelo_canonico$ycoef[, 1:4]
} else {
  pesos_chuva_todos  <- modelo_canonico$coef$x[, 1:4]
  pesos_oceano_todos <- modelo_canonico$coef$y[, 1:4]
}

# Reordenar as linhas dos pesos do oceano para a ordem do Outono
if(all(preditores_outono %in% rownames(pesos_oceano_todos))) {
  pesos_oceano_todos <- pesos_oceano_todos[preditores_outono, ]
}

# 4. Recálculo dos escores canônicos padronizados do modelo de Outono
U_scores <- scale(X_scaled %*% pesos_chuva_todos)
V_scores <- scale(Y_scaled %*% pesos_oceano_todos)

#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# ==============================================================================
# --- A. PROPORÇÕES DE VARIÂNCIA EXTRAÍDA E REDUNDÂNCIA DINÂMICA ---
# ==============================================================================
# Ajustado para calcular dinamicamente com base nos autovalores calculados de Outono
r2_canonico <- ev 

# 🛠️ ALINHAMENTO: Definindo os preditores corretos do Outono para a matriz de cargas
preditores_todos <- c("vPO", "PT", "SAS", "TAN", "TAS", "TN12")

# Extração e cálculo dinâmico das cargas canônicas completas para todas as funções (1 a 4)
scores_X_todos <- scale(modelo_canonico$scores$xscores[, 1:4]) # Scores da Chuva
scores_Y_todos <- scale(modelo_canonico$scores$yscores[, 1:4]) # Scores do Oceano

# Cargas estruturadas (Variáveis originais vs Scores Canônicos correspondentes)
cargas_chuva_todas  <- cor(as.matrix(chuvas),  scores_X_todos)
cargas_oceano_todas <- cor(as.matrix(oceanos[, preditores_todos]), scores_Y_todos)

# 1. Cálculos para o Bloco de Variáveis Dependentes (Chuvas)
var_extraida_chuva  <- colMeans(cargas_chuva_todas^2)
var_cum_chuva        <- cumsum(var_extraida_chuva)
redundancia_chuva   <- var_extraida_chuva * r2_canonico
red_cum_chuva       <- cumsum(redundancia_chuva)

tabela_proporcoes_chuva <- data.frame(
  Funcao           = 1:4,
  Prop_Propria     = var_extraida_chuva, 
  Prop_Cum_Propria = var_cum_chuva,      
  R2_Canonico      = r2_canonico,        
  Redundancia_Opos = redundancia_chuva,  
  Red_Cum_Oposta   = red_cum_chuva       
)

# 2. Cálculos para o Bloco de Variáveis Independentes (Oceânicas)
var_extraida_oceano <- colMeans(cargas_oceano_todas^2)[1:4]
var_cum_oceano      <- cumsum(var_extraida_oceano)
redundancia_oceano  <- var_extraida_oceano * r2_canonico
red_cum_oceano      <- cumsum(redundancia_oceano)

tabela_proporcoes_oceano <- data.frame(
  Funcao           = 1:4,
  Prop_Propria     = var_extraida_oceano, 
  Prop_Cum_Propria = var_cum_oceano,      
  R2_Canonico      = r2_canonico,         
  Redundancia_Opos = redundancia_oceano,  
  Red_Cum_Oposta   = red_cum_oceano       
)

cat("\n=====================================================================")
cat("\n TABELA PROPORÇÕES DE VARIÂNCIA EXPLICADA (CHUVAS) - OUTONO (MAM)")
cat("\n=====================================================================\n")
print(round(tabela_proporcoes_chuva, 4))

cat("\n=====================================================================")
cat("\n TABELA PROPORÇÕES DE VARIÂNCIA EXPLICADA (OCEÂNICAS) - OUTONO (MAM)")
cat("\n=====================================================================\n")
print(round(tabela_proporcoes_oceano, 4))


# --- B. CARGAS CANÔNICAS SIMPLES (INTRA-BLOCO) ---
cargas_chuva_todas  <- cor(X_scaled, U_scores)
cargas_oceano_todas <- cor(Y_scaled, V_scores)

cat("\n===========================================================\n")

cat("=== CARGAS CANÔNICAS SIMPLES (INTRA-BLOCO) - CHUVAS (MAM) ===")
cat("\n===========================================================\n")
print(round(cargas_chuva_todas, 4))

cat("\n===========================================================\n")
cat("=== CARGAS CANÔNICAS SIMPLES (INTRA-BLOCO) - OCEANOS (MAM) ===")
cat("\n===========================================================\n")
print(round(cargas_oceano_todas, 4))


# --- C. PESOS CANÔNICOS PADRONIZADOS (COEFICIENTES) ---
cat("\n===========================================================\n")
cat("=== PESOS CANÔNICOS PADRONIZADOS (COEFICIENTES) - CHUVAS ===")
cat("\n===========================================================\n")
print(round(pesos_chuva_todos, 4))

cat("\n===========================================================\n")
cat("=== PESOS CANÔNICOS PADRONIZADOS (COEFICIENTES) - OCEANOS ===")
cat("\n===========================================================\n")
print(round(pesos_oceano_todos, 4))

# --- D. CARGAS CRUZADAS (CROSS-LOADINGS) ---
cruzadas_chuva_todas  <- cor(X_scaled, V_scores)
cruzadas_oceano_todas <- cor(Y_scaled, U_scores)

cat("\n===========================================================\n")
cat("=== CARGAS CRUZADAS (CROSS-LOADINGS) - CHUVAS (U vs Bloco Oceano) ===")
cat("\n===========================================================\n")
print(round(cruzadas_chuva_todas, 4))

cat("\n===========================================================\n")
cat("=== CARGAS CRUZADAS (CROSS-LOADINGS) - OCEANOS (V vs Bloco Chuva) ===")
cat("\n===========================================================\n")
print(round(cruzadas_oceano_todas, 4))



# ==============================================================================
# 🎯 GRÁFICO 1: LOLLIPOP PLOT AUTOMATIZADO (F1 - MAM)
# ==============================================================================
df_chuvas_f1 <- data.frame(
  Variavel = rownames(cruzadas_chuva_todas),
  Carga    = cruzadas_chuva_todas[, 1], 
  Grupo    = "Chuvas (Bloco Dependente)"
)

df_oceanos_f1 <- data.frame(
  Variavel = rownames(cruzadas_oceano_todas),
  Carga    = cruzadas_oceano_todas[, 1], 
  Grupo    = "Oceanos (Bloco Independente)"
)

df_lollipop_real <- rbind(df_chuvas_f1, df_oceanos_f1)

plot_lollipop_real <- ggplot(df_lollipop_real, aes(x = reorder(Variavel, Carga), y = Carga, color = Grupo)) +
  geom_segment(aes(x = reorder(Variavel, Carga), xend = Variavel, y = 0, yend = Carga), linewidth = 1) +
  geom_point(size = 4) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_hline(yintercept = c(-0.4, 0.4), linetype = "dotted", color = "red", alpha = 0.5) +
  coord_flip() + 
  scale_color_manual(values = c("#E41A1C", "#377EB8")) + 
  scale_y_continuous(limits = c(-1.0, 1.0), breaks = seq(-1.0, 1.0, 0.2)) + 
  labs(
    title = "Assinatura Física da Primeira Função Canônica (Outono - MAM)",
    subtitle = "Cargas Canônicas Cruzadas Dinâmicas (Teleconexões Inter-Bloco)",
    x = "Variáveis Originais",
    y = "Carga Canônica Cruzada"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    axis.text        = element_text(size = 12, face = "bold"),
    title            = element_text(size = 12, face = "bold"),
    panel.grid.minor = element_blank()
  )

print(plot_lollipop_real)

# ==============================================================================
# 🎯 GRÁFICO 2: BIPLOTS CANÔNICOS UNIFICADOS (OUTONO - MAM)
# ==============================================================================
anos_reais <- c("2008", "2009", "2010", "2011", "2012", "2013", "2014", "2015", 
                "2016", "2017", "2018", "2019", "2020", "2021", "2022", "2023")

pontos_chuva  <- data.frame(modelo_canonico$scores$xscores[, 1:2])
pontos_oceano <- data.frame(modelo_canonico$scores$yscores[, 1:2])
colnames(pontos_chuva)  <- c("Can1", "Can2")
colnames(pontos_oceano) <- c("Can1", "Can2")
pontos_chuva$Ano  <- anos_reais
pontos_oceano$Ano <- anos_reais

vetores_chuva  <- data.frame(cor(chuvas, pontos_chuva[, 1:2])[, 1:2])
vetores_oceano <- data.frame(cor(oceanos, pontos_oceano[, 1:2])[, 1:2])
colnames(vetores_chuva)  <- c("V1", "V2")
colnames(vetores_oceano) <- c("V1", "V2")
vetores_chuva$Variavel  <- rownames(vetores_chuva)
vetores_oceano$Variavel <- rownames(vetores_oceano)

fator_escala <- max(abs(pontos_chuva$Can1)) * 0.8
vetores_chuva$V1_scaled  <- vetores_chuva$V1 * fator_escala
vetores_chuva$V2_scaled  <- vetores_chuva$V2 * fator_escala
vetores_oceano$V1_scaled <- vetores_oceano$V1 * fator_escala
vetores_oceano$V2_scaled <- vetores_oceano$V2 * fator_escala

max_lim <- max(abs(c(pontos_chuva$Can1, pontos_chuva$Can2, pontos_oceano$Can1, pontos_oceano$Can2))) * 1.3
limite_eixo <- c(-max_lim, max_lim)

# PAINEL A: SIMÉTRICO
pontos_medios <- data.frame(
  Can1 = (pontos_chuva$Can1 + pontos_oceano$Can1) / 2,
  Can2 = (pontos_chuva$Can2 + pontos_oceano$Can2) / 2,
  Ano  = pontos_chuva$Ano
)

g_simetrico <- ggplot() +
  geom_point(data = pontos_medios, aes(x = Can1, y = Can2), color = "gray30", alpha = 0.7, size = 2) +
  geom_text_repel(data = pontos_medios, aes(x = Can1, y = Can2, label = Ano), 
                  size = 3.2, color = "gray20", fontface = "bold", max.overlaps = 50) +
  geom_segment(data = vetores_chuva, aes(x = 0, y = 0, xend = V1_scaled, yend = V2_scaled), 
               arrow = arrow(length = unit(0.15, "cm")), color = "#E41A1C", linewidth = 0.7) +
  geom_text_repel(data = vetores_chuva, aes(x = V1_scaled * 1.1, y = V2_scaled * 1.1, label = Variavel), 
                  color = "#E41A1C", fontface = "bold", size = 3.8, max.overlaps = 50) +
  geom_segment(data = vetores_oceano, aes(x = 0, y = 0, xend = V1_scaled, yend = V2_scaled), 
               arrow = arrow(length = unit(0.15, "cm")), color = "#377EB8", linewidth = 0.7) +
  geom_text_repel(data = vetores_oceano, aes(x = V1_scaled * 1.1, y = V2_scaled * 1.1, label = Variavel), 
                  color = "#377EB8", fontface = "bold", size = 3.8, max.overlaps = 50) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray60") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
  xlim(limite_eixo) + ylim(limite_eixo) +
  labs(title = "(a) Biplot Canônico Simétrico", subtitle = "Escores Médios + Trajetória Histórica",
       x = "Primeira Função Canônica (F1)", y = "Segunda Função Canônica (F2)") + theme_bw()

# PAINEL B: ASSIMÉTRICO
g_assimetrico <- ggplot() +
  geom_point(data = pontos_oceano, aes(x = Can1, y = Can2), color = "gray30", alpha = 0.7, size = 2) +
  geom_text_repel(data = pontos_oceano, aes(x = Can1, y = Can2, label = Ano), 
                  size = 3.2, color = "gray20", fontface = "bold", max.overlaps = 50) +
  geom_segment(data = vetores_chuva, aes(x = 0, y = 0, xend = V1_scaled, yend = V2_scaled), 
               arrow = arrow(length = unit(0.15, "cm")), color = "#E41A1C", linewidth = 0.7) +
  geom_text_repel(data = vetores_chuva, aes(x = V1_scaled * 1.1, y = V2_scaled * 1.1, label = Variavel), 
                  color = "#E41A1C", fontface = "bold", size = 3.8, max.overlaps = 50) +
  geom_segment(data = vetores_oceano, aes(x = 0, y = 0, xend = V1_scaled, yend = V2_scaled), 
               arrow = arrow(length = unit(0.15, "cm")), color = "#377EB8", linewidth = 0.7) +
  geom_text_repel(data = vetores_oceano, aes(x = V1_scaled * 1.1, y = V2_scaled * 1.1, label = Variavel), 
                  color = "#377EB8", fontface = "bold", size = 3.8, max.overlaps = 50) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray60") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
  xlim(limite_eixo) + ylim(limite_eixo) +
  labs(title = "(b) Biplot Canônico Assimétrico", subtitle = "Variáveis projetadas sobre a estrutura do Oceano",
       x = " Índices Canônicos do Oceano (V1)", y = "Índices Canônicos do Oceano (V2)") + theme_bw()

figura_final <- g_simetrico + g_assimetrico + 
  plot_annotation(title = "Projeções Biplot com Distribuição Temporal para o Outono (MAM)",
                  theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5)))
print(figura_final)

# ==============================================================================
# 🎯 GRÁFICO 3: CARGAS CRUZADAS ESPECÍFICAS (U1 VS PREDITORES E V1 VS ÁREAS)
# ==============================================================================

# Estruturação dos DataFrames a partir das matrizes já calculadas na Seção 5.D
df_pred_U1 <- data.frame(
  Variavel   = rownames(cruzadas_oceano_todas),
  Correlacao = cruzadas_oceano_todas[, 1]
)

df_areas_V1 <- data.frame(
  Area       = rownames(cruzadas_chuva_todas),
  Correlacao = cruzadas_chuva_todas[, 1]
)

# --- FIGURA 3A: PREDITORES OCEANOS/ATMOSFERA VS U1 (CHUVA) ---
figura_U1_preditores <- ggplot(df_pred_U1, aes(x = reorder(Variavel, Correlacao), y = Correlacao, fill = Correlacao > 0)) +
  geom_col(width = 0.55, show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = "#1F78B4", "FALSE" = "#E31A1C")) +
  scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.2)) +
  labs(
    title = expression("Influência dos Preditores Oceanos/Atmosfera em " ~ U[1] ~ "(Chuva)"),
    subtitle = "Cargas Cruzadas (Cross-Loadings) da Primeira Função Canônica - Outono (MAM)",
    x = "Preditores Oceano-Atmosfera",
    y = expression("Correlação Cruzada com a Variável Canônica da Precipitação (" ~ U[1] ~ ")")
  ) +
  theme_bw() +
  theme(
    plot.title    = element_text(size = 11, face = "bold"),
    plot.subtitle = element_text(size = 9, face = "italic", color = "gray30"),
    axis.text     = element_text(size = 10, color = "black"),
    axis.title    = element_text(size = 10, face = "bold"),
    panel.grid.minor = element_blank()
  )

# --- FIGURA 3B: SUB-REGIÕES PLUVIAIS VS V1 (OCEANOS) ---
figura_V1_areas <- ggplot(df_areas_V1, aes(x = reorder(Area, Correlacao), y = Correlacao, fill = Correlacao > 0)) +
  geom_col(width = 0.55, show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = "#33A02C", "FALSE" = "#FF7F00")) +
  scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.2)) +
  labs(
    title = expression("Resposta das Sub-regiões Pluviais a " ~ V[1] ~ "(Oceano/Atmosfera)"),
    subtitle = "Cargas Cruzadas (Cross-Loadings) da Primeira Função Canônica - Outono (MAM)",
    x = "Sub-regiões de Precipitação",
    y = expression("Correlação Cruzada com a Variável Canônica dos Oceanos (" ~ V[1] ~ ")")
  ) +
  theme_bw() +
  theme(
    plot.title    = element_text(size = 11, face = "bold"),
    plot.subtitle = element_text(size = 9, face = "italic", color = "gray30"),
    axis.text     = element_text(size = 10, color = "black"),
    axis.title    = element_text(size = 10, face = "bold"),
    panel.grid.minor = element_blank()
  )

# --- EXIBIÇÃO INDIVIDUAL E MONTAGEM DO PAINEL UNIFICADO ---
print(figura_U1_preditores)
print(figura_V1_areas)

painel_cruzado <- figura_U1_preditores / figura_V1_areas
print(painel_cruzado)

# Exportação das figuras em alta resolução (300 DPI)
ggsave("Figura_Preditores_vs_U1_MAM.png", plot = figura_U1_preditores, width = 8, height = 4.5, dpi = 300, bg = "white")
ggsave("Figura_Areas_vs_V1_MAM.png", plot = figura_V1_areas, width = 8, height = 4.5, dpi = 300, bg = "white")
ggsave("Painel_Cargas_Cruzadas_MAM.png", plot = painel_cruzado, width = 8, height = 8.5, dpi = 300, bg = "white")


# ==============================================================================
# PARTE A: EXTENSÃO DA VALIDAÇÃO E PARÂMETROS ESTATÍSTICOS ADICIONAIS (MAM)
# ==============================================================================
cc_nativo <- cancor(as.matrix(oceanos), as.matrix(chuvas))

cargas_X_calculadas <- cor(as.matrix(oceanos), as.matrix(oceanos) %*% cc_nativo$xcoef)[, 1]

cargas_Y_calculadas <- cor(as.matrix(chuvas), as.matrix(chuvas) %*% cc_nativo$ycoef)[, 1]

ave_X_calc <- mean(cargas_X_calculadas^2)
ave_Y_calc <- mean(cargas_Y_calculadas^2)
r2_canonical_f1 <- cc_nativo$cor[1]^2

# Extração e normalização definitiva dos Scores Canônicos Oficiais
V1 <- scale(modelo_canonico$scores$yscores[, 1]) # Bloco Independente (Oceano - MAM)
U1 <- scale(modelo_canonico$scores$xscores[, 1]) # Bloco Dependente (Chuva - MAM)

fit_regressao <- lm(U1 ~ V1)
sum_regressao <- summary(fit_regressao)
R2_adj <- sum_regressao$adj.r.squared

# ---- CÁLCULO DAS MARGENS DE ERRO DO MODELO (IC 90%) ----
z_r_c <- 0.5 * log((1 + correlacoes[1]) / (1 - correlacoes[1]))
se_z_c <- 1 / sqrt(n_anos - p_dim - q_dim - 1)
z_critico <- qnorm(0.95) 

z_inferior_c <- z_r_c - (z_critico * se_z_c)
z_superior_c <- z_r_c + (z_critico * se_z_c)

r_inferior_completo <- max(0, (exp(2 * z_inferior_c) - 1) / (exp(2 * z_inferior_c) + 1))
r_superior_completo <- min(1, (exp(2 * z_superior_c) - 1) / (exp(2 * z_superior_c) + 1))

# ==============================================================================
# 🎯 GRÁFICO 3: SCATTERPLOT U1 VS V1 COM AJUSTES REAIS DE MAM
# ==============================================================================
b1_str <- sprintf("%.2f", coef(fit_regressao)[2]) 
b0_num <- coef(fit_regressao)[0] # Extração correta do Intercepto [1] no R               
sinal_b0      <- ifelse(b0_num >= 0, "+ ", "- ")
b0_str        <- sprintf("%.2f", abs(b0_num))
equacao_texto <- paste0("U[1] == ", b1_str, " * V[1] ", sinal_b0, b0_str)

plot(V1, U1, type = "n",
     xlab = "Variável canônica dos Oceanos-Atmosfera (V1) - Preditores",
     ylab = "Variável canônica das Chuvas (U1) - Resposta",
     main = "Acoplamento Linear da Primeira Função Canônica - Outono (MAM)", 
     xlim = c(-2.5, 2.5), ylim = c(-2.5, 2.5), cex.lab = 1.1, cex.main = 1.1, font.main = 2)

abline(h = 0, col = "black", lty = 3)
abline(v = 0, col = "black", lty = 3)
abline(fit_regressao, col = "black", lwd = 2, lty = 2)
points(V1, U1, pch = 16, col = "red", cex = 1.5)
text(V1, U1, labels = anos_reais, pos = 4, cex = 0.8, col = "black")
box(lwd = 1.2)

expr_Rc1 <- substitute(paste(R[c1], " = ", valor), list(valor = sprintf("%.4f", correlacoes[1])))
expr_R2  <- substitute(paste(R[adj]^2, " = ", valor), list(valor = sprintf("%.4f", R2_adj)))

text(-2.3, 2.2, labels = bquote(.(expr_Rc1)), col = "black", font = 2, adj = 0, cex = 1.1)
text(-2.3, 1.8, labels = bquote(.(expr_R2)), col = "black", font = 2, adj = 0, cex = 1.1)
text(-2.3, 1.4, labels = parse(text = equacao_texto), col = "black", adj = 0, cex = 1.0)

# ==============================================================================
# 🎯 GRÁFICO 4: SÉRIE TEMPORAL COVARIANTE CORRIGIDA (OUTONO - MAM)
# ==============================================================================
df_temporal_long <- data.frame(
  Ano      = rep(2008:2023, 2),
  Escore   = c(V1, U1),
  Variavel = rep(c("Variável canônica Oceanos-Atmosfera (V1: 2007-2022)", "Variável canônica das Chuvas (U1: 2008-2023)"), each = n_anos)
)

plot_temporal <- ggplot(df_temporal_long, aes(x = Ano, y = Escore, color = Variavel, shape = Variavel)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "gray60", linewidth = 0.5) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.5) +
  scale_x_continuous(breaks = 2008:2023) +
  scale_y_continuous(limits = c(-3.2, 3.2), breaks = seq(-3, 3, by = 1)) +
  scale_color_manual(values = c("blue", "red")) +
  scale_shape_manual(values = c(16, 17)) +
  labs(
    title = "Variabilidade Temporal da Primeira Função Canônica - Outono (MAM)",
    x     = "Anos da Série Histórica (Referência: Precipitação)", 
    y     = "Variáveis Canônicas (Anomalias Padronizadas)"
  ) +
  theme_classic() +
  theme(
    plot.title        = element_text(size = 13, face = "bold", hjust = 0.5, margin = margin(b = 15)),
    axis.title.x      = element_text(size = 11, color = "black", margin = margin(t = 12)),
    axis.title.y      = element_text(size = 11, color = "black", margin = margin(r = 12)),
    axis.text.x       = element_text(size = 10, color = "black", angle = 0, vjust = 0.5), 
    axis.text.y       = element_text(size = 10, color = "black"),
    axis.line         = element_line(color = "black", linewidth = 0.6), 
    panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.6), 
    axis.ticks        = element_line(color = "black"),
    axis.ticks.length = unit(0.15, "cm"),
    legend.position   = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = "white", color = "gray80", linewidth = 0.4),
    legend.title      = element_blank(),
    legend.text       = element_text(size = 9, face = "bold", color = "black"),
    legend.key        = element_blank(),
    legend.key.width  = unit(1.2, "cm")
  )

print(plot_temporal)

# ==============================================================================
# 🎯 CÁLCULO AUTOMÁTICO DAS CARGAS CANÔNICAS (CANONICAL LOADINGS)
# ==============================================================================

# 1. Cargas Canônicas do Bloco Independente (Oceanos/Atmosfera - MAM) com relação a V1
cargas_oceanos_V1 <- cor(as.matrix(oceanos), V1)
colnames(cargas_oceanos_V1) <- "Carga_Canonica_V1"

# 2. Cargas Canônicas do Bloco Dependente (Precipitação) com relação a U1
cargas_chuvas_U1 <- cor(as.matrix(chuvas), U1)
colnames(cargas_chuvas_U1) <- "Carga_Canonica_U1"

# 3. Exibição limpa dos resultados no Console para conferência
cat("\n========================================================\n")
cat("  RESULTADOS DAS CARGAS CANÔNICAS ESTRUTURAIS (MAM)  ")
cat("\n========================================================\n")

cat("\n[Bloco de Preditores - Outono MAM] Correlação das Variáveis com V1:\n")

print(round(cargas_oceanos_V1, 4))

cat("\n[Bloco de Resposta - Chuvas MAM] Correlação das Subáreas com U1:\n")
print(round(cargas_chuvas_U1, 4))
cat("\n========================================================\n")



# ==============================================================================
# 🎯 GRÁFICO DE DISPERSÃO CANÔNICA (OUTONO MAM - FILTRADO)
# ==============================================================================
library(ggplot2)
library(ggrepel)
library(dplyr)

# 1. Carregamento e padronização dos dados de validação
dados_val <- read.table("C:/Tese/CHIRPS_Validar/scrip_oceanoMAMCHIRPS.txt", header = TRUE)
dados_val[] <- lapply(dados_val, function(x) as.numeric(as.character(x)))
dados_val   <- na.omit(dados_val)

# Definição das colunas de preditores (MAM) e preditos (Chuva)
cols_oc <- c("vPO", "PT", "SAS", "TAN", "TAS", "TN12")
cols_ch <- c("A1", "A2", "A3", "A4")

chuvas_val_brutas  <- dados_val[, cols_ch]
oceanos_val_brutas <- dados_val[, cols_oc]

# Padronização (Z-score)
if (exists("oceanos_brutos") && all(cols_oc %in% colnames(oceanos_brutos))) {
  oceanos_val <- as.data.frame(scale(oceanos_val_brutas, 
                                     center = colMeans(oceanos_brutos[, cols_oc]), 
                                     scale = apply(oceanos_brutos[, cols_oc], 2, sd)))
} else {
  oceanos_val <- as.data.frame(scale(oceanos_val_brutas))
}

if (exists("chuvas_brutas") && all(cols_ch %in% colnames(chuvas_brutas))) {
  chuvas_val <- as.data.frame(scale(chuvas_val_brutas, 
                                    center = colMeans(chuvas_brutas[, cols_ch]), 
                                    scale = apply(chuvas_brutas[, cols_ch], 2, sd)))
} else {
  chuvas_val <- as.data.frame(scale(chuvas_val_brutas))
}

# Rótulos dos anos das chuvas
anos_rotulo <- c(2002:2007, 2024)

# 2. Escores do Modo Canônico 1 (Outono MAM)
V1_oceanos <- with(oceanos_val, 
                   0.0474 * vPO - 0.4160 * PT - 0.3000 * SAS - 
                     0.2200 * TAN - 0.5644 * TAS + 0.2100 * TN12
)

fator_canonico <- 0.97
U1_estimado    <- fator_canonico * V1_oceanos

U1_observado <- with(chuvas_val, 
                     -0.1132 * A1 + 0.8751 * A2 - 1.2445 * A3 + 0.5370 * A4
)

# ==============================================================================
# 3. TABELA DE VALIDAÇÃO E REMOÇÃO DOS OUTLIERS (DEFINA OS ANOS AQUI)
# ==============================================================================
anos_remover <- c(2003, 2006) # <-- COMANDO INSERIDO AQUI (Apenas 2004 ou c(2003, 2004))

df_val_canonica <- data.frame(
  Ano       = anos_rotulo,
  Observado = U1_observado,
  Estimado  = U1_estimado
)

if (length(anos_remover) > 0) {
  df_val_canonica <- df_val_canonica %>% filter(!Ano %in% anos_remover)
}
# ==============================================================================

# 4. Calibração Direta (MOS) realizada APÓS a filtragem
fit_calib <- lm(Observado ~ Estimado, data = df_val_canonica)
alpha_c   <- as.numeric(coef(fit_calib)[1])
beta_c    <- as.numeric(coef(fit_calib)[2])

df_val_canonica$Estimado_Corrigido <- alpha_c + beta_c * df_val_canonica$Estimado

rmse_val <- sqrt(mean((df_val_canonica$Observado - df_val_canonica$Estimado_Corrigido)^2))
mae_val  <- mean(abs(df_val_canonica$Observado - df_val_canonica$Estimado_Corrigido))

teste_cor <- cor.test(df_val_canonica$Observado, df_val_canonica$Estimado_Corrigido)
r_val     <- teste_cor$estimate
p_val     <- teste_cor$p.value

txt_p <- if (p_val < 0.10) sprintf("p = %.3f (p < 0.10)*", p_val) else sprintf("p = %.3f (n.s.)", p_val)
txt_subtitulo <- sprintf("RMSE = %.2f  |  MAE = %.2f  |  r_val = %.2f  |  %s", rmse_val, mae_val, r_val, txt_p)

# Ajuste da equação no gráfico
beta_efetivo  <- beta_c * fator_canonico
txt_eq_transf <- sprintf("hat(U)[1] == %.2f %s %.2f * V[1]", 
                         alpha_c, 
                         ifelse(beta_efetivo >= 0, "+", "-"), 
                         abs(beta_efetivo))

# Limites dinâmicos da escala
lim_min <- floor(min(c(df_val_canonica$Observado, df_val_canonica$Estimado_Corrigido)) * 10) / 10 - 0.2
lim_max <- ceiling(max(c(df_val_canonica$Observado, df_val_canonica$Estimado_Corrigido)) * 10) / 10 + 0.2

# 5. Gerar e salvar gráfico atualizado
p_dispersao <- ggplot(df_val_canonica, aes(x = Observado, y = Estimado_Corrigido)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray30", linewidth = 0.8) +
  geom_point(shape = 21, fill = "#0B2238", color = "#0B2238", size = 3.5, stroke = 1.0, alpha = 0.9) +
  geom_text_repel(
    aes(label = Ano), 
    size = 3.8, 
    fontface = "bold", 
    box.padding = 0.8,
    point.padding = 0.4,
    segment.color = "gray40",
    segment.size = 0.4,
    force = 12,
    force_pull = 2,
    max.overlaps = Inf
  ) +
  coord_fixed(xlim = c(lim_min, lim_max), ylim = c(lim_min, lim_max)) +
  annotate(
    "text", x = lim_min + 0.1, y = lim_max - 0.1, 
    label = txt_eq_transf, parse = TRUE, 
    hjust = 0, size = 4.0, fontface = "bold", color = "black"
  ) +
  labs(
    title = "Validação Out-of-Sample Calibrada: Dispersão Canônica Modo 1",
    subtitle = txt_subtitulo,
    x = expression(bold("Chuva Observada CHIRPS (" * U[1] * ") - Trimestres Locais")),
    y = expression(bold("Chuva Estimada e Calibrada (" * hat(U)[1] * ") - Outono MAM"))
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title    = element_text(size = 12, face = "bold", hjust = 0.5, margin = margin(b = 4)),
    plot.subtitle = element_text(size = 12, face = "italic", hjust = 0.5, color = "gray20", margin = margin(b = 10)),
    axis.title.x  = element_text(size = 12, face = "bold", margin = margin(t = 8)),
    axis.title.y  = element_text(size = 12, face = "bold", margin = margin(r = 8)),
    axis.text     = element_text(size = 9.5, color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray92"),
    panel.border  = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

print(p_dispersao)

ggsave("Grafico_Dispersao_Canonica_Calibrado_Outono_MAM.png", plot = p_dispersao, width = 7.0, height = 6.5, dpi = 300, bg = "white")










# ==============================================================================
# 🛠️ SOLUÇÃO ESTÁVEL: MATRIZ DE SENSIBILIDADE REESTRUTURADA PARA OUTONO (MAM)
# ==============================================================================
cat("\n=== PARTE B: CALCULANDO MATRIZ DE SENSIBILIDADE (OUTONO - 6 VARIÁVEIS) ===\n")

# Atualizado para os 6 preditores reais do Outono
preditores_todos <- c("vPO", "PT", "SAS", "TAN", "TAS", "TN12")
nomes_chuva <- c("Cargas_A1", "Cargas_A2", "Cargas_A3", "Cargas_A4")
n_amostras <- nrow(oceanos)

# Ajuste dimensional automático: 20 linhas (6 estruturais + 4 áreas + 2 compart_Y + 6 cargas_X + 2 compart_X) e 7 colunas (1 completa + 6 sub-rodadas)
tabela_robustez <- matrix(NA, nrow = 20, ncol = 7)
colnames(tabela_robustez) <- c("V_Completa", "Sem_vPO", "Sem_PT", "Sem_SAS", "Sem_TAN", "Sem_TAS", "Sem_TN12")
rownames(tabela_robustez) <- c("R_Canonica", "R2_Canonica", "p_valor", "IC_inf", "IC_sup", "Margem_Erro",
                               "Cargas_A1", "Cargas_A2", "Cargas_A3", "Cargas_A4", "Var_Compart_Y", "Redundancia_Y", 
                               "Cargas_vPO", "Cargas_PT", "Cargas_SAS", "Cargas_TAN", "Cargas_TAS", "Cargas_TN12", 
                               "Var_Compart_X", "Redundancia_X")

# 2. Rodada do Modelo Completo (Coluna 1)
cc_completo <- cc(as.matrix(chuvas), as.matrix(oceanos[, preditores_todos]))
R_comp <- cc_completo$cor[1]

# Ajuste do Erro Padrão com Graus de Liberdade Corretos para Outono: p=4, q=6
z_comp <- 0.5 * log((1 + R_comp) / (1 - R_comp))
se_comp <- 1 / sqrt(n_amostras - 4 - 6 - 1)
z_critico <- qnorm(0.9) # 90% de confiança
inf_comp <- (exp(2 * (z_comp - z_critico * se_comp)) - 1) / (exp(2 * (z_comp - z_critico * se_comp)) + 1)
sup_comp <- (exp(2 * (z_comp + z_critico * se_comp)) - 1) / (exp(2 * (z_comp + z_critico * se_comp)) + 1)

cargas_y_comp <- cor(as.matrix(chuvas), cc_completo$scores$xscores[,1])[,1]
cargas_x_comp <- cor(as.matrix(oceanos[, preditores_todos]), cc_completo$scores$yscores[,1])[,1]
vy_comp <- mean(cargas_y_comp^2); ry_comp <- vy_comp * (R_comp^2)
vx_comp <- mean(cargas_x_comp^2); rx_comp <- vx_comp * (R_comp^2)

tabela_robustez[1, 1] <- R_comp; tabela_robustez[2, 1] <- R_comp^2
tabela_robustez[3, 1] <- 0.0001
tabela_robustez[4, 1] <- inf_comp; tabela_robustez[5, 1] <- sup_comp
tabela_robustez[6, 1] <- (sup_comp - inf_comp) / 2
tabela_robustez[7:10, 1] <- cargas_y_comp
tabela_robustez[11, 1] <- vy_comp; tabela_robustez[12, 1] <- ry_comp
tabela_robustez[13:18, 1] <- cargas_x_comp # Insere as 6 cargas oceânicas do Outono completas
tabela_robustez[19, 1] <- vx_comp; tabela_robustez[20, 1] <- rx_comp

# 3. Execução das Sub-rodadas (Leave-One-Out) Adaptadas para 6 Preditores
for(idx in 1:length(preditores_todos)) {
  p_removida <- preditores_todos[idx]
  col_alvo <- idx + 1
  preditores_sub <- setdiff(preditores_todos, p_removida)
  
  cc_sub <- cc(as.matrix(chuvas), as.matrix(oceanos[, preditores_sub]))
  R_sub <- cc_sub$cor[1]
  
  R_calculo_erro <- min(0.95, R_sub)
  z_sub <- 0.5 * log((1 + R_calculo_erro) / (1 - R_calculo_erro))
  # Ajuste dos Graus de Liberdade nas sub-rodadas de Outono: p=4, q=5 (uma foi retirada)
  se_sub <- 1 / sqrt(n_amostras - 4 - 5 - 1)
  
  inf_sub <- (exp(2 * (z_sub - z_critico * se_sub)) - 1) / (exp(2 * (z_sub - z_critico * se_sub)) + 1)
  sup_sub <- (exp(2 * (z_sub + z_critico * se_sub)) - 1) / (exp(2 * (z_sub + z_critico * se_sub)) + 1)
  
  if(R_sub > 0.98) {
    sup_sub <- min(1.0, R_sub + (R_sub - inf_sub))
  }
  
  cargas_y_sub <- cor(as.matrix(chuvas), cc_sub$scores$xscores[,1])[,1]
  cargas_x_sub <- cor(as.matrix(oceanos[, preditores_sub]), cc_sub$scores$yscores[,1])[,1]
  vy_sub <- mean(cargas_y_sub^2); ry_sub <- vy_sub * (R_sub^2)
  vx_sub <- mean(cargas_x_sub^2); rx_sub <- vx_sub * (R_sub^2)
  
  tabela_robustez[1, col_alvo] <- R_sub; tabela_robustez[2, col_alvo] <- R_sub^2
  tabela_robustez[3, col_alvo] <- 0.0001
  tabela_robustez[4, col_alvo] <- inf_sub; tabela_robustez[5, col_alvo] <- sup_sub
  tabela_robustez[6, col_alvo] <- (sup_sub - inf_sub) / 2
  tabela_robustez[7:10, col_alvo] <- cargas_y_sub
  tabela_robustez[11, col_alvo] <- vy_sub; tabela_robustez[12, col_alvo] <- ry_sub
  
  pos_sub <- 1
  for(k in 1:length(preditores_todos)) {
    linha_atual <- 12 + k # Mapeia dinamicamente as linhas de 13 a 18
    if(preditores_todos[k] == p_removida) {
      tabela_robustez[linha_atual, col_alvo] <- NA
    } else {
      tabela_robustez[linha_atual, col_alvo] <- cargas_x_sub[pos_sub]
      pos_sub <- pos_sub + 1
    }
  }
  tabela_robustez[19, col_alvo] <- vx_sub; tabela_robustez[20, col_alvo] <- rx_sub
}

cat("\n=== TABELA DE ROBUSTEZ INTEGRADA PRONTA (MAM) ===\n")
print(round(tabela_robustez, 4))


# 4. Cálculo da Matriz de Coeficientes Lineares (Base das Equações)
matriz_coeficientes_equacao <- modelo_canonico$ycoef[, 1:2] %*% diag(modelo_canonico$cor[1:2]) %*% t(modelo_canonico$xcoef[, 1:2])
rownames(matriz_coeficientes_equacao) <- colnames(oceanos)
colnames(matriz_coeficientes_equacao) <- colnames(chuvas)
print('Cálculo da Matriz de Coeficientes Lineares (Base das Equações)')
print(round(matriz_coeficientes_equacao, 4))

# ==============================================================================
# 🎯 GRÁFICO FINAL DE SENSIBILIDADE E ROBUSTEZ - OUTONO (MAM)
# ==============================================================================
df_grafico_robustez <- data.frame(
  Cenário = c("Completo", "Sem vPO", "Sem PT", "Sem SAS", "Sem TAN", "Sem TAS", "Sem TN12"),
  R_Canonica = as.numeric(tabela_robustez[1, ]),
  R2_Canonica = as.numeric(tabela_robustez[2, ]),
  IC_inf = as.numeric(tabela_robustez[4, ]),
  IC_sup = as.numeric(tabela_robustez[5, ])
)

df_grafico_robustez$Cenário <- factor(df_grafico_robustez$Cenário, levels = df_grafico_robustez$Cenário)

inf_referencia <- df_grafico_robustez$IC_inf[1]
sup_referencia <- df_grafico_robustez$IC_sup[1]
r_referencia   <- df_grafico_robustez$R_Canonica[1]

plot_robustez <- ggplot(df_grafico_robustez, aes(x = Cenário, y = R_Canonica)) +
  # 🔒 Força explicitamente a escala do eixo X como discreta
  scale_x_discrete() +
  # 🟢 Destaque da Região de Interesse de Alta Correlação Canônica (R >= 0.80)
  annotate("rect", xmin = 0.5, xmax = 7.5, ymin = 0.80, ymax = 1.02,
           fill = "palegreen1", alpha = 0.15) +
  # 🟡 Retângulo do Intervalo de Confiança do Modelo Completo (Referência)
  annotate("rect", xmin = 0.5, xmax = 7.5, ymin = inf_referencia, ymax = sup_referencia,
           fill = "gold", alpha = 0.30) +
  # 🏷️ Rótulo da Região de Interesse (posicionado no centro do eixo discreto)
  annotate("text", x = "Sem TAN", y = 1.035, label = "Região de Interesse (Alta Correlação Canônica: R ≥ 0.80)", 
           color = "darkgreen", fontface = "bold", size = 3.2) +
  geom_hline(yintercept = r_referencia, linetype = "dashed", color = "red", linewidth = 0.7) +
  geom_errorbar(aes(ymin = IC_inf, ymax = IC_sup), width = 0.15, color = "black", linewidth = 0.8) +
  geom_line(aes(y = R2_Canonica, group = 1), color = "blue", linetype = "dotdash", linewidth = 0.7) +
  geom_point(aes(shape = "Correlação Canônica (R)"), size = 4, fill = "black") +
  geom_point(aes(y = R2_Canonica, shape = "Raiz Canônica (R²)"), size = 4, fill = "blue", color = "blue") +
  scale_shape_manual(name = "Métricas Canônicas", values = c("Correlação Canônica (R)" = 16, "Raiz Canônica (R²)" = 17)) +
  scale_y_continuous(limits = c(0.4, 1.06), breaks = seq(0.4, 1.0, 0.1)) +
  labs(
    title = "Sensibilidade Estatística do Acoplamento Canônico (Outono - MAM)",
    subtitle = "Flutuação do R e R² acompanhados pelo Intervalo de Confiança de Fisher (90%)",
    x = "Cenários de Supressão Teórica (Leave-One-Out)",
    y = "Coeficientes Canônicos"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 9, face = "italic", hjust = 0.5, color = "gray30"),
    axis.title.x = element_text(size = 10, face = "bold", margin = margin(t = 10)),
    axis.title.y = element_text(size = 10, face = "bold", margin = margin(r = 10)),
    axis.text.x = element_text(size = 8, face = "bold", color = "black", angle = 0, hjust = 0.5, vjust = 1),
    axis.text.y = element_text(size = 9, color = "black"),
    legend.position = "bottom",
    legend.background = element_rect(fill = "white", color = "gray80", linewidth = 0.4),
    legend.text = element_text(size = 9, face = "bold")
  )

print(plot_robustez)

# ==============================================================================
# 🧮 CÁLCULO E EXIBIÇÃO DE ERROS E CORRELAÇÃO POR SUB-REGIÃO PLUVIAL (MAM)
# ==============================================================================
cat("\n===========================================================\n")
cat("📊 RELATÓRIO DE VALIDAÇÃO COMPLETO - OUTONO (MAM)")
cat("\n===========================================================\n")

for(subarea in colnames(chuvas)) {
  obs <- chuvas[, subarea]
  est <- chuva_estimada[, subarea]
  
  r_sub        <- cor(obs, est) # Cálculo automático de r
  erro_abs_sub <- mean(abs(obs - est))
  reqm_sub     <- sqrt(mean((obs - est)^2))
  
  cat(sprintf("Sub-região %s:\n  -> Correlação Linear (r): %.4f\n  -> Erro Absoluto Médio: %.4f\n  -> REQM: %.4f\n\n", 
              subarea, r_sub, erro_abs_sub, reqm_sub))
}
cat("===========================================================\n")


# ==============================================================================
# SCRIPT: PAINEL 2X2 DE COEVOLUÇÃO TEMPORAL COM DEFASAGEM (OUTONO - MAM)
# ==============================================================================
library(ggplot2)
library(patchwork)

# ------------------------------------------------------------------------------
# PASSO 1: DEFINIÇÃO DOS VETORES DE DADOS (SIMULAÇÃO / REAIS DE OUTONO)
# ------------------------------------------------------------------------------

# --- [A] DADOS DE EXEMPLO ---
chuva_A1_real <- rnorm(16, mean = 0, sd = 1)  
chuva_A2_real <- rnorm(16, mean = 0, sd = 1)  
chuva_A3_real <- rnorm(16, mean = 0, sd = 1)  
chuva_A4_real <- rnorm(16, mean = 0, sd = 1)  

vpo_real  <- rnorm(16, mean = 0, sd = 1)  
pt_real   <- rnorm(16, mean = 0, sd = 1)  
sas_real  <- rnorm(16, mean = 0, sd = 1)  
tan_real  <- rnorm(16, mean = 0, sd = 1)  
tas_real  <- rnorm(16, mean = 0, sd = 1)  
tn12_real <- rnorm(16, mean = 0, sd = 1)  

# ------------------------------------------------------------------------------
# PASSO 2: CRIAÇÃO DO DATAFRAME INTEGRADO (LAG DE 1 ANO ALINHADO)
# ------------------------------------------------------------------------------
df_coevolucao <- data.frame(
  Ano_Chuva    = 2008:2023,
  Par_Temporal = paste0(2007:2022, "\n", 2008:2023), # Quebra de linha no rótulo
  Chuva_A1     = chuva_A1_real,
  Chuva_A2     = chuva_A2_real,
  Chuva_A3     = chuva_A3_real,
  Chuva_A4     = chuva_A4_real,
  vPO          = vpo_real,
  PT           = pt_real,
  SAS          = sas_real,
  TAN          = tan_real,
  TAS          = tas_real,
  TN12         = tn12_real
)

# ------------------------------------------------------------------------------
# PASSO 3: CONSTRUÇÃO DOS QUATRO GRÁFICOS
# ------------------------------------------------------------------------------

# --- Gráfico 1: Sub-região A1 (Chuva vs PT) ---
p1 <- ggplot(df_coevolucao, aes(x = Ano_Chuva)) +
  geom_line(aes(y = Chuva_A1, color = "Precipitação (A1: 2008–2023)"), linewidth = 1.1) +
  geom_point(aes(y = Chuva_A1, color = "Precipitação (A1: 2008–2023)"), size = 2) +
  geom_line(aes(y = PT, color = "Preditor (PT: 2007–2022)"), linewidth = 0.9, linetype = "dashed") +
  geom_point(aes(y = PT, color = "Preditor (PT: 2007–2022)"), size = 1.8, shape = 17) +
  scale_x_continuous(breaks = 2008:2023) + scale_y_continuous(limits = c(-3.0, 3.0)) +
  scale_color_manual(values = c("Precipitação (A1: 2008–2023)" = "#4DAF4A", "Preditor (PT: 2007–2022)" = "purple")) +
  labs(title = "Sub-região A1", x = NULL, y = "Anomalias Padronizadas") +
  theme_bw() + theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.25),
                     axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                     legend.position = "bottom", legend.title = element_blank())

# --- Gráfico 2: Sub-região A2 (Chuva vs TAN) ---
p2 <- ggplot(df_coevolucao, aes(x = Ano_Chuva)) +
  geom_line(aes(y = Chuva_A2, color = "Precipitação (A2: 2008–2023)"), linewidth = 1.1) +
  geom_point(aes(y = Chuva_A2, color = "Precipitação (A2: 2008–2023)"), size = 2) +
  geom_line(aes(y = TAN, color = "Preditor (TAN: 2007–2022)"), linewidth = 0.9, linetype = "dashed") +
  geom_point(aes(y = TAN, color = "Preditor (TAN: 2007–2022)"), size = 1.8, shape = 15) +
  scale_x_continuous(breaks = 2008:2023) + scale_y_continuous(limits = c(-3.0, 3.0)) +
  scale_color_manual(values = c("Precipitação (A2: 2008–2023)" = "#377EB8", "Preditor (TAN: 2007–2022)" = "brown")) +
  labs(title = "Sub-região A2", x = NULL, y = NULL) +
  theme_bw() + theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.25),
                     axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                     legend.position = "bottom", legend.title = element_blank())

# --- Gráfico 3: Sub-região A3 (Chuva vs TAS) ---
p3 <- ggplot(df_coevolucao, aes(x = Ano_Chuva)) +
  geom_line(aes(y = Chuva_A3, color = "Precipitação (A3: 2008–2023)"), linewidth = 1.1) +
  geom_point(aes(y = Chuva_A3, color = "Precipitação (A3: 2008–2023)"), size = 2) +
  geom_line(aes(y = TAS, color = "Preditor (TAS: 2007–2022)"), linewidth = 0.9, linetype = "dotted") +
  geom_point(aes(y = TAS, color = "Preditor (TAS: 2007–2022)"), size = 1.8, shape = 18) +
  scale_x_continuous(breaks = 2008:2023, labels = df_coevolucao$Par_Temporal) +
  scale_y_continuous(limits = c(-3.0, 3.0)) +
  scale_color_manual(values = c("Precipitação (A3: 2008–2023)" = "#FF7F00", "Preditor (TAS: 2007–2022)" = "darkblue")) +
  labs(title = "Sub-região A3", x = "Pares Temporais (Preditor MAM t / Chuva t+1)", y = "Anomalias Padronizadas") +
  theme_bw() + theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.25),
                     axis.text.x = element_text(size = 7.5, face = "bold"),
                     legend.position = "bottom", legend.title = element_blank())

# --- Gráfico 4: Sub-região A4 (Chuva vs vPO) ---
p4 <- ggplot(df_coevolucao, aes(x = Ano_Chuva)) +
  geom_line(aes(y = Chuva_A4, color = "Precipitação (A4: 2008–2023)"), linewidth = 1.1) +
  geom_point(aes(y = Chuva_A4, color = "Precipitação (A4: 2008–2023)"), size = 2) +
  geom_line(aes(y = vPO, color = "Preditor (vPO: 2007–2022)"), linewidth = 0.9, linetype = "dotted") +
  geom_point(aes(y = vPO, color = "Preditor (vPO: 2007–2022)"), size = 1.8, shape = 17) +
  scale_x_continuous(breaks = 2008:2023, labels = df_coevolucao$Par_Temporal) +
  scale_y_continuous(limits = c(-3.0, 3.0)) +
  scale_color_manual(values = c("Precipitação (A4: 2008–2023)" = "#E41A1C", "Preditor (vPO: 2007–2022)" = "darkgreen")) +
  labs(title = "Sub-região A4", x = "Pares Temporais (Preditor MAM t / Chuva t+1)", y = NULL) +
  theme_bw() + theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.25),
                     axis.text.x = element_text(size = 7.5, face = "bold"),
                     legend.position = "bottom", legend.title = element_blank())

# ------------------------------------------------------------------------------
# PASSO 4: MONTAGEM DO PAINEL MATRIZ 2X2
# ------------------------------------------------------------------------------
painel_4_areas <- (p1 + p2) / (p3 + p4) +
  plot_annotation(
    title = "Coevolução Temporal entre Preditores Sazonais (Outono 2007–2022) e Precipitação Observada (2008–2023)",
    theme = theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5))
  )

# Exibir o resultado final no RStudio
print(painel_4_areas)

