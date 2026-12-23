# ============================================================
# 每个受试者4种主层类型下的全部潜在结局 + 随机分配
# ============================================================
#
# 核心思路：
#   每个受试者 i 有 4 种主层类型下的潜在结局：
#     Y1a, Y0a — 如果 i 是 Always-taker
#     Y1c, Y0c — 如果 i 是 Complier
#     Y1d, Y0d — 如果 i 是 Defier
#     Y1n, Y0n — 如果 i 是 Never-taker
#
#   其中 Y1g = Y[1, S_g(1)]，Y0g = Y[0, S_g(0)]
#   即该类型下 Z=1 和 Z=0 的自然潜在结局
#
#   然后随机抽取：
#     G ~ Multinomial(A, C, D, N)  — 受试者落入哪种类型
#     Z ~ Bernoulli(0.5)           — 随机分组
#
#   观测值：
#     S = S_G(Z)  — 由类型和分组决定
#     Y = Y_{Z, G} — 对应类型下对应分组的潜在结局
# ============================================================

set.seed(2026)
n <- 100000  

# ---- 1. 为每个受试者生成4种类型下的潜在结局 ----
# 不存在个体异质性
X <- 0
eps <- matrix(rnorm(n * 8, 0, 3), nrow = n)  # 8个潜在结局各用不同噪声

alpha <- 120
beta  <- -5   # (S=1)的效应
gamma <- -20    # 分组直接效应

# 类型 → (S(1), S(0))
#   A: (1,1)  → Y1a = Y[1,1], Y0a = Y[0,1]
#   C: (1,0)  → Y1c = Y[1,1], Y0c = Y[0,0]
#   D: (0,1)  → Y1d = Y[1,0], Y0d = Y[0,1]
#   N: (0,0)  → Y1n = Y[1,0], Y0n = Y[0,0]

# Y[z,s] = alpha + beta*s + gamma*z + 2*X + eps
# A: Y1a=Y[1,1], Y0a=Y[0,1]
Y1a <- alpha + beta*1 + gamma*1 + 2*X + eps[,1] + 10 # 强制Y1a与Y1c不同
Y0a <- alpha + beta*1 + gamma*0 + 2*X + eps[,2]

# C: Y1c=Y[1,1], Y0c=Y[0,0]
Y1c <- alpha + beta*1 + gamma*1 + 2*X + eps[,3]
Y0c <- alpha + beta*0 + gamma*0 + 2*X + eps[,4]

# D: Y1d=Y[1,0], Y0d=Y[0,1]
Y1d <- alpha + beta*0 + gamma*1 + 2*X + eps[,5]
Y0d <- alpha + beta*1 + gamma*0 + 2*X + eps[,6]

# N: Y1n=Y[1,0], Y0n=Y[0,0]
Y1n <- alpha + beta*0 + gamma*1 + 2*X + eps[,7]
Y0n <- alpha + beta*0 + gamma*0 + 2*X + eps[,8]

# ---- 2. 随机分配主层类型 G 和分组 Z ----
G <- sample(c("A","C","D","N"), n, replace = TRUE, prob = c(0.15, 0.50, 0.10, 0.25))
Z <- rbinom(n, 1, 0.5)

# ---- 3. 根据 G 和 Z 提取观测值 ----
# S 的取值由类型决定
S1 <- ifelse(G %in% c("A","C"), 1, 0)
S0 <- ifelse(G %in% c("A","D"), 1, 0)
S_obs <- ifelse(Z == 1, S1, S0)

# Y = 对应类型下对应分组的潜在结局
Y_obs <- numeric(n)
for (i in 1:n) {
  Y_obs[i] <- if (G[i]=="A") { if (Z[i]==1) Y1a[i] else Y0a[i] }
         else if (G[i]=="C") { if (Z[i]==1) Y1c[i] else Y0c[i] }
         else if (G[i]=="D") { if (Z[i]==1) Y1d[i] else Y0d[i] }
         else                { if (Z[i]==1) Y1n[i] else Y0n[i] }
}

# ---- 4. 组装完整数据表 ----
dat <- data.frame(
  ID   = 1:n,
  G    = G,
  Z    = Z,
  Y1a  = round(Y1a, 1),
  Y0a  = round(Y0a, 1),
  Y1c  = round(Y1c, 1),
  Y0c  = round(Y0c, 1),
  Y1d  = round(Y1d, 1),
  Y0d  = round(Y0d, 1),
  Y1n  = round(Y1n, 1),
  Y0n  = round(Y0n, 1),
  S_obs = S_obs,
  Y_obs = round(Y_obs, 1),
  stringsAsFactors = FALSE
)

# 标注哪个潜在结局被激活
dat$activated <- paste0("Y", Z, tolower(G))


# E[Y_{1,1}] 实际观察到的Z=1且S=1时的结局
E_Y11 <- mean(dat$Y_obs[Z==1 & S_obs==1])

#E[Y_{1,1}]=Y1a*0.15/(0.15+0.50)+Y1c*0.50/(0.15+0.50) 理论上的期望
Y1a_t <- alpha + beta*1 + gamma*1 + 2*X + 10
Y1c_t <- alpha + beta*1 + gamma*1 + 2*X 

E_Y11_ <- Y1a_t*0.15/(0.15+0.50) + Y1c_t*0.50/(0.15+0.50)
