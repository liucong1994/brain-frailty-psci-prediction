# 数据整理：原始宽表 -> 分析数据 ---------------------------------------------
# 输入：input/PSCI_数据_.xlsx（只读）；输出：results/data_neat.rds
# 缺失码按变量字典：-9 未记录、-8 不适用、-7 无法评估；分类变量中 9 = 不详

library(tidyverse)
library(readxl)

path_raw <- "input/PSCI_数据_.xlsx"
codes_missing <- c(-9, -8, -7)

to_num <- \(x) suppressWarnings(as.numeric(x))
clean_num <- \(x) if_else(to_num(x) %in% codes_missing, NA_real_, to_num(x))
clean_unknown <- \(x) if_else(to_num(x) == 9, NA_real_, to_num(x))

# 全部筛查后进入宽表的患者（含未纳入者，用于 IPW 与流程图）
data_eligible <- read_excel(path_raw, sheet = "主分析宽表", guess_max = 5000) |>
  transmute(
    id = SCR_ID,
    center = factor(SCR_CTR, levels = c("A", "B", "C", "D")),
    adm_date = as.Date(SCR_ADM_DATE),
    year = as.integer(format(adm_date, "%Y")),
    period = factor(if_else(year <= 2023, "2020-2023", "2024-2025")),
    included = SCR_INCL,
    # 人口学与卒中前状态
    age = to_num(DEM_AGE),
    sex_female = as.numeric(to_num(DEM_SEX) == 2),
    edu = clean_num(DEM_EDU_Y),
    htn = clean_unknown(COM_HTN),
    dm = clean_unknown(COM_DM),
    af = clean_unknown(COM_AF),
    dlp = clean_unknown(COM_DLP),
    prior_stroke = clean_unknown(COM_PRIOR_STROKE),
    smoking = clean_unknown(COM_SMK),
    alcohol = clean_unknown(COM_ALC),
    pre_mrs = clean_num(PRE_MRS),
    pre_cfs = clean_num(PRE_CFS),
    pre_cog_decline = as.numeric(to_num(PRE_COG_FINAL) == 1),
    # 急性期
    onset_to_adm_h = to_num(SCR_ONSET2ADM_H),
    nihss = clean_num(ADM_NIHSS),
    nihss24 = clean_num(NIHSS_24H),
    sbp = clean_num(VIT_SBP),
    glucose = clean_num(LAB_GLU),
    alb = clean_num(LAB_ALB),
    sii = clean_num(SII),
    pni = clean_num(PNI),
    nlr = clean_num(NLR),
    toast = clean_unknown(TOAST),
    ivt = to_num(TX_IVT),
    evt = to_num(TX_EVT),
    kubota = clean_num(DYSPH_KUBOTA),
    dysph = to_num(DYSPH),
    comp_any = to_num(COMP_ANY),
    los = clean_num(LOS_DAYS),
    disch_mrs = clean_num(DISCH_MRS),
    # 影像（modality: 1 = MRI-BFS 可评分，2 = 仅 CT，-9 = 无评分）
    mri_within72 = to_num(IMG_MRI_WITHIN72),
    mri_within7d = to_num(IMG_MRI_WITHIN7D),
    modality = to_num(IMG_MODALITY),
    cortical = clean_num(INF_CORTICAL),
    bfs = clean_num(BFS_TOTAL),
    mta = clean_num(BFS_MTA),
    fazekas = clean_num(BFS_FAZ_DWMH),
    lacunes = clean_num(BFS_LACUNES),
    ventricle = clean_num(BFS_VENT),
    ctbfs = clean_num(CTBFS_TOTAL),
    img_blind = to_num(IMG_BLIND),
    # 2 周 landmark
    lm_day = clean_num(LM_DAY),
    lm_nihss = clean_num(LM_NIHSS),
    lm_kubota = clean_num(LM_KUBOTA),
    lm_rehab = clean_unknown(LM_REHAB_2W),
    lm_comp = clean_num(LM_COMP_ANY),
    lm_mrs = clean_num(LM_MRS),
    lm_alt_discharge = clean_num(LM_ALT_DISCHARGE),
    lm_cog_total = clean_num(LM_COG_TOTAL),
    # 3 个月结局
    out_valid = to_num(OUT_VALID),
    out_day = clean_num(OUT_DAY),
    out_window = to_num(OUT_WINDOW),
    moca_adj = clean_num(MOCA_ADJ),
    out_psci = to_num(OUT_PSCI),
    out_psci_lu = to_num(OUT_PSCI_LU),
    out_psci_unedu = to_num(OUT_PSCI_UNEDU),
    out_strict = to_num(OUT_STRICT_MULTI),
    dom_exec = clean_num(DOM_EXEC),
    dom_lang = clean_num(DOM_LANG),
    dom_attn = clean_num(DOM_ATTN),
    dom_mem = clean_num(DOM_MEM),
    imp_exec = to_num(DOM_IMP_EXEC),
    imp_lang = to_num(DOM_IMP_LANG),
    imp_attn = to_num(DOM_IMP_ATTN),
    imp_mem = to_num(DOM_IMP_MEM),
    n_domains_impaired = clean_num(DOM_N_IMP),
    out_mrs = clean_num(OUT_MRS),
    out_new_disease = to_num(OUT_NEW_DIS),
    out_death = to_num(OUT_DEATH),
    visit_mode = to_num(OUT_VISIT_MODE)
  ) |>
  mutate(
    log2_sii = log2(sii),
    development = as.numeric(center != "D"),
    lm_dysph = as.numeric(lm_kubota >= 3),
    lm_cohort = !is.na(lm_day) & between(lm_day, 7, 17),
    img_group = case_when(
      modality == 1 ~ "MRI-BFS",
      modality == 2 ~ "CT only",
      .default = "Not scored"
    )
  )

# 分析集：纳入且有主结局（MoCA 教育校正总分 < 26）
data_analysis <- data_eligible |>
  filter(included == 1, !is.na(out_psci))

write_rds(list(eligible = data_eligible, analysis = data_analysis), "results/data_neat.rds")
