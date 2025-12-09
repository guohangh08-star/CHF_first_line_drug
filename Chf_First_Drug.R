#####  1) LOAD CORE MIMIC-IV TABLES ####
# Project: CHF Drug Use Analysis (MIMIC-IV hospital data)
pkgs <- c(
  "tidyverse", "data.table", "janitor", "lubridate", "stringr",
  "comorbidity", "survival", "splines", "broom", "future", "future.apply", "dplyr"
)

inst <- setdiff(pkgs, rownames(installed.packages()))
if (length(inst)) install.packages(inst, repos="https://cloud.r-project.org")
invisible(lapply(pkgs, library, character.only = TRUE))

# Drug classification dictionary for subgroup analysis
drug_dict <- list(
  # --- FOUNDATIONAL THERAPIES ---
  angiotensin_receptor_neprilysin_inhibitors = c(
    "sacubitril valsartan"
  ),
  
  ace_inhibitors = c(
    "lisinopril", "enalapril", "captopril", "quinapril", "ramipril", "moexipril"
  ),
  
  angiotensin_receptor_blockers = c(
    "valsartan", "losartan", "irbesartan"
  ),
  
  beta_blockers = c(
    "carvedilol", "metoprolol succinate", "metoprolol", "bisoprolol"
  ),
  
  mineralocorticoid_receptor_antagonists = c(
    "spironolactone", "eplerenone"
  ),
  
  sglt2_inhibitors = c(
    "dapagliflozin", "empagliflozin"
  ),
  
  # --- ADJUNCT HF THERAPIES ---
  nitrate_hydralazine = c(
    "isosorbide dinitrate", "isosorbide mononitrate", "hydralazine", "nitroglycerin"
  ),
  
  ivabradine = c("ivabradine"),
  cardiac_glycosides = c("digoxin"),
  
  # --- DIURETICS ---
  loop_diuretics = c(
    "furosemide", "torsemide", "bumetanide", "ethacrynic acid"
  ),
  
  thiazide_diuretics = c(
    "metolazone", "hydrochlorothiazide", "chlorthalidone", "chlorothiazide"
  ),
  
  # --- ACUTE HF / SHOCK ---
  inotropes = c("dobutamine", "dopamine", "milrinone"),
  vasodilators = c("nitroglycerin", "nitroprusside"),
  vasopressors = c("norepinephrine", "epinephrine", "vasopressin", "phenylephrine"),
  
  # --- ANTICOAGULATION ---
  anticoagulants = c("warfarin", "heparin", "enoxaparin", "apixaban", "rivaroxaban"),
  
  # --- ANTIPLATELETS ---
  antiplatelets = c("aspirin", "clopidogrel", "ticagrelor", "prasugrel"),
  
  # --- STATINS ---
  statins = c("atorvastatin", "rosuvastatin", "pravastatin", "simvastatin"),
  
  # --- ELECTROLYTES ---
  potassium_supplements = c("potassium chloride", "potassium bicarbonate", "potassium citrate"),
  magnesium_supplements = c("magnesium sulfate", "magnesium oxide"),
  calcium_replacements = c("calcium gluconate", "calcium chloride"),
  phosphate_replacements = c("potassium phosphate", "sodium phosphate"),
  
  # --- COMMON COMORBIDITY MEDS ---
  diabetes_meds = c("insulin", "metformin"),
  antiarrhythmics = c("amiodarone")
)

#  Remove classes that contain only ONE drug  #
drug_dict <- drug_dict[sapply(drug_dict, length) > 1]

# Flatten drug list to a unique set for prescription filtering
DRUGS_FOCUS <- unique(unlist(drug_dict))
DRUGS_FOCUS <- str_replace_all(DRUGS_FOCUS, " ", "_")

DAY_STEP_HR <- 24
DATA_DIR <- "/lustre/home/bzhu/work/mimic/"


# These tables must be available in your R environment or loaded from CSV.
DAY_STEP_HR <- 24                                              # day-length in hours for panelization

patients      <- fread(file.path(DATA_DIR,"hosp/patients.csv.gz"))      |> clean_names() |> as_tibble()   # demographics (anchor_age, gender)
admissions    <- fread(file.path(DATA_DIR,"hosp/admissions.csv.gz"))    |> clean_names() |> as_tibble()   # hadm-level times, race, insurance, outcome
diagnoses_icd <- fread(file.path(DATA_DIR,"hosp/diagnoses_icd.csv.gz")) |> clean_names() |> as_tibble()   # ICD codes for cohort & CCI
prescriptions <- fread(file.path(DATA_DIR,"hosp/prescriptions.csv.gz")) |> clean_names() |> as_tibble()   # medication orders with times/dose


admissions <- admissions |> mutate(admittime = ymd_hms(admittime), dischtime = ymd_hms(dischtime))

# Load BMI from OMR (subject-level median; keep realistic range, then impute median)
{
  omr <- fread(file.path(DATA_DIR, "hosp/omr.csv.gz")) |> clean_names() |> as_tibble()
  omr$result_name[omr$result_name == "BMI (kg/m2)"] <- "BMI"
  omr_bmi <- omr |>
    filter(result_name == "BMI") |>
    mutate(
      chartdate    = suppressWarnings(lubridate::ymd(chartdate)),
      result_value = suppressWarnings(as.numeric(result_value))
    ) |>
    filter(!is.na(result_value) & is.finite(result_value))
  
  bmi_per_admit <- omr_bmi |>
    group_by(subject_id) |>
    summarise(BMI = median(result_value, na.rm = TRUE), .groups = "drop") |>
    mutate(
      BMI = ifelse(BMI < 10 | BMI > 60, NA, BMI)  # replace BMI > 60 with NA
      # Optionally: also filter implausibly low values
      # BMI = ifelse(BMI < 10 | BMI > 60, NA, BMI)
    )
}
admissions <- admissions |>
  left_join(bmi_per_admit |> select(subject_id, BMI), by = "subject_id")

# Simplify race categories 
top2_races <- admissions |> count(race, sort = TRUE) |> slice_head(n = 2) |> pull(race)
admissions <- admissions |> mutate(race = if_else(race %in% top2_races, race, "Others"))

# 3) BASELINE COVARIATES 
base_demo <- admissions |>
  select(subject_id, hadm_id, admittime, insurance, race, BMI) |>
  left_join(patients |> select(subject_id, anchor_age, gender), by="subject_id") |>
  mutate(age=anchor_age, female=if_else(str_to_upper(gender)=="F",1,0)) |>
  select(subject_id, hadm_id, age, female, insurance, race, BMI)


icd9_chf <- c("428", paste0("428.",0:9))
icd10_chf_prefix <- "I50"

# dx_chf icd info
dx_chf <- diagnoses_icd |>
  mutate(icd_version_num = if_else(icd_version=="10",10L,9L),
         code_clean = str_replace_all(icd_code,"[^A-Za-z0-9.]","")) |>
  filter( (icd_version_num==9  & (code_clean %in% icd9_chf | str_starts(code_clean,"428"))) |
            (icd_version_num==10 &  str_starts(code_clean, icd10_chf_prefix)) ) |>
  distinct(subject_id, hadm_id)

length(unique(dx_lung$subject_id))

# admissions + icd info
index_chf <- admissions |>
  semi_join(dx_chf, by=c("subject_id","hadm_id")) |>
  arrange(subject_id, admittime) |>
  group_by(subject_id) |>
  slice_min(order_by=admittime, n=1) |>
  ungroup() |>
  mutate(index_admit=admittime, index_discharge=dischtime) |>
  select(subject_id, hadm_id, index_admit, index_discharge, insurance, race, hospital_expire_flag)

dx_for_cci <- diagnoses_icd |>
  semi_join(index_chf, by=c("subject_id","hadm_id")) |>
  transmute(hadm_id, code=icd_code, vocab=if_else(icd_version=="10","icd10","icd9"))

# get CHF # DEFINE CHF COHORT 
{
  library(dplyr)
  library(stringr)
  library(comorbidity)
  
  # --- 1. Rename code column + detect ICD version
  dx_for_cci <- dx_for_cci %>%
    rename(icd_code = code) %>%
    mutate(icd_version = if_else(str_detect(icd_code, "^[A-Za-z]"), "10", "9"))
  
  # --- 2. Split ICD-9 and ICD-10
  dx_icd9  <- dx_for_cci %>% filter(icd_version == "9")
  dx_icd10 <- dx_for_cci %>% filter(icd_version == "10")
  
  # --- 3. Compute Charlson separately for ICD9 and ICD10
  cci9 <- comorbidity(
    dx_icd9,
    id = "hadm_id",
    code = "icd_code",
    map = "charlson_icd9_quan",
    assign0 = TRUE
  )
  
  cci10 <- comorbidity(
    dx_icd10,
    id = "hadm_id",
    code = "icd_code",
    map = "charlson_icd10_quan",
    assign0 = TRUE
  )
  
  # --- 4. Merge, using OR logic
  cci_tbl <- bind_rows(cci9, cci10) %>%
    group_by(hadm_id) %>%
    summarise(across(where(is.numeric), max, na.rm = TRUE))
  
}
cci_tbl <- as_tibble(cci_tbl)
# Fix: Explicitly reference cci_tbl inside mutate to avoid scoping issue
cci_tbl <- cci_tbl |> mutate(charlson = rowSums(dplyr::select(cci_tbl, where(is.numeric) & !matches("^hadm_id$")), na.rm = TRUE))

covars <- base_demo |>
  left_join(cci_tbl |> select(hadm_id, charlson), by="hadm_id") |>
  mutate(charlson = replace_na(charlson,0))

# CLEAN PRESCRIPTIONS
{
  prescriptions$drug = str_replace_all(prescriptions$drug, " ", "_")
  prescriptions$drug = str_replace_all(prescriptions$drug, "-", "_")
  
  library(stringr)
  library(dplyr)
  library(lubridate)
  
  # Escape spaces for regex and build a single pattern:
  drug_patterns <- str_replace_all(DRUGS_FOCUS, " ", "\\\\s+")
  
  DRUG_REGEX <- regex(
    paste0("\\b(", paste(drug_patterns, collapse = "|"), ")\\b"),
    ignore_case = TRUE
  )
  
  presc_clean <- prescriptions |>
    semi_join(index_chf, by=c("subject_id","hadm_id")) |>
    mutate(drug_lower = str_squish(str_to_lower(coalesce(drug,""))),
           starttime  = ymd_hms(starttime),
           stoptime   = ymd_hms(stoptime),
           dose_val   = suppressWarnings(as.numeric(dose_val_rx))) |>
    inner_join(index_chf |> select(subject_id, hadm_id, index_admit, index_discharge),
               by=c("subject_id","hadm_id")) |>
    filter(str_detect(drug_lower, DRUG_REGEX))
  
  length(unique(presc_clean$drug_lower))
  unique(presc_clean$drug_lower)
  
  presc_clean$drug_lower[presc_clean$drug_lower == "lidocaine_0.5%/epinephrine"] = "epinephrine"
  presc_clean$drug_lower[presc_clean$drug_lower == "lidocaine_2%/epinephrine"] = "epinephrine"
  presc_clean$drug_lower[presc_clean$drug_lower == "jardiance(empagliflozin)"] = "empagliflozin"
  presc_clean$drug_lower[presc_clean$drug_lower == "janumet_xr_(sitagliptin/metformin)"] = "metformin"
  presc_clean$drug_lower[presc_clean$drug_lower == "sacubitril/valsartan(lcz696)"] = "valsartan"
  presc_clean$drug_lower[presc_clean$drug_lower == "sacubitril/valsartan"] = "valsartan"
  
}

presc_clean <- presc_clean |>
  mutate(start_hr = as.numeric(difftime(starttime, index_admit, units="hours")),
         stop_hr  = as.numeric(difftime(coalesce(stoptime, index_discharge), index_admit, units="hours"))) |>
  filter(!is.na(start_hr) & start_hr >= 0 & start_hr < as.numeric(difftime(index_discharge,index_admit,units="hours")))

# choose drugs
{
  # Drug case number
  {
    drug_counts <- presc_clean |>
      distinct(subject_id, drug_lower) |>
      count(drug_lower, name = "Patient_Count") |>
      arrange(desc(Patient_Count))
    
    p_drug_bar <- ggplot(drug_counts,
                         aes(x = reorder(drug_lower, Patient_Count),
                             y = Patient_Count)) +
      geom_col(fill = "steelblue", width = 0.7) +
      geom_text(aes(label = Patient_Count),
                hjust = -0.1, size = 2.5) +
      coord_flip(clip = "off") +
      expand_limits(y = max(drug_counts$Patient_Count) * 1.15) +  # ⬅ add headroom
      theme_bw(base_size = 7) +
      labs(x = "Drug", y = "Number of Patients")
    
    ggsave("Patient_Counts_By_Drug_ori.pdf", p_drug_bar, width = 3, height = 5)
    
    low_count_drugs <- drug_counts |>
      filter(Patient_Count < 500) |>
      pull(drug_lower)
    
    drug_dict <- lapply(drug_dict, function(drugs) {
      setdiff(drugs, low_count_drugs)
    })
    
    #  Remove classes that contain only ONE drug  #
    drug_dict <- drug_dict[sapply(drug_dict, length) > 1]
    
    drug_dict <- lapply(drug_dict, function(drug_vec) {
      gsub(" ", "_", drug_vec)
    })
    
    # Convert updated drug_dict to a tidy table
    drug_table <- do.call(
      rbind,
      lapply(names(drug_dict), function(class_name) {
        data.frame(
          class = class_name,
          drug  = drug_dict[[class_name]],
          stringsAsFactors = FALSE
        )
      })
    )
    
    # sort by case number
    {
      count_vec <- setNames(drug_counts$Patient_Count, drug_counts$drug_lower)
      
      drug_dict_ordered <- lapply(drug_dict, function(drugs) {
        # look up counts for these drugs
        counts <- count_vec[drugs]
        
        # order by count, decreasing; NA (if any) go to the end
        drugs[order(counts, decreasing = TRUE, na.last = TRUE)]
      })
      
    }
    drug_dict = drug_dict_ordered
    # Export to CSV
    write.csv(drug_table, "updated_drug_dict.csv", row.names = FALSE)
    
    #  2. Collapse drugs within each class 
    drug_list_table <- drug_table %>%
      group_by(class) %>%
      summarise(
        drugs = paste(drug, collapse = ", "),
        .groups = "drop"
      )
    
    #  3. Print the table 
    write.csv(drug_list_table, "updated_drug_list_table.csv", row.names = FALSE)
    
    # Flatten drug list to a unique set for prescription filtering
    DRUGS_FOCUS <- unique(unlist(drug_dict))
    DRUGS_FOCUS <- str_replace_all(DRUGS_FOCUS, " ", "_")
    
    presc_clean = presc_clean[presc_clean$drug_lower %in% DRUGS_FOCUS,]

  }
}

admissions = admissions[(admissions$subject_id %in% unique(presc_clean$subject_id)) & (admissions$hadm_id %in% cci_tbl$hadm_id[cci_tbl$chf ==1]),]

patient_list = unique(admissions$subject_id)

diagnoses_icd = diagnoses_icd[diagnoses_icd$subject_id %in% patient_list,]
covars = covars[covars$subject_id %in% patient_list,]
index_chf = index_chf[index_chf$subject_id %in% patient_list,]
base_demo = base_demo[base_demo$subject_id %in% patient_list,]
dx_chf = dx_chf[dx_chf$subject_id %in% patient_list,]
cci_tbl = cci_tbl[cci_tbl$hadm_id %in% unique(admissions$hadm_id),]

# 4) OUTCOMES
outcomes <- index_chf |> transmute(subject_id, hadm_id, in_hosp_death = as.integer(hospital_expire_flag==1))

# icu_inc <- transfers |>
#  semi_join(index_chf, by=c("subject_id","hadm_id")) |>
#  mutate(is_icu = str_detect(str_to_upper(coalesce(careunit, "")), "ICU")) |>
#  group_by(subject_id, hadm_id) |>
#  summarise(icu_incident = as.integer(any(is_icu, na.rm=TRUE)), .groups="drop")


#  5) PROFILE
# in hospital death
{
  library(dplyr)
  library(ggplot2)
  library(scales)
  
  p_death <- outcomes |>
    mutate(in_hosp_death = factor(in_hosp_death, levels = c(0,1),
                                  labels = c("Survived", "Deceased"))) |>
    count(in_hosp_death, name = "n") |>
    mutate(pct = n / sum(n)) |>
    ggplot(aes(x = in_hosp_death, y = n)) +
    geom_col(width = 0.6, fill = "steelblue", color = "white") +
    geom_text(
      aes(label = paste0(percent(pct, accuracy = 0.1))),
      vjust = 1.3, color = "black", size = 2.5
    ) +
    theme_bw(base_size = 6) +
    labs(x = "In-Hospital Outcome", y = "Number of Patients") +
    theme(
      axis.title.x = element_text(size = 7),
      axis.title.y = element_text(size = 7),
      axis.text    = element_text(size = 6)
    )
  ggsave("Deceased_Distribution_SteelBlue.pdf", plot = p_death, width = 1.5, height = 1.5)
}

# BMI distribution
{
  bmi_df <- base_demo %>% filter(is.finite(BMI))
  p_bmi <- ggplot(bmi_df, aes(x = BMI)) +
    geom_density(fill = "steelblue", alpha = 0.3, color = "steelblue", linewidth = 0.6) +
    theme_bw(base_size = 6) +
    labs(x = "Body Mass Index (kg/m²)", y = "Density") +
    theme(
      plot.title = element_text(size = 6, face = "bold", hjust = 0.5),
      axis.title.x = element_text(size = 7),
      axis.title.y = element_text(size = 7),
      axis.text    = element_text(size = 6),
      panel.grid.minor = element_blank()
    )
  ggsave("BMI_Distribution_SteelBlue.pdf", plot = p_bmi, width = 1.5, height = 1.5)
}

# First hospitalization duration
{
  stay_durations <- admissions |>
    semi_join(index_chf, by = c("subject_id", "hadm_id")) |>
    group_by(subject_id) |>
    slice_min(order_by = admittime, n = 1, with_ties = FALSE) |>
    ungroup() |>
    mutate(stay_days = as.numeric(difftime(dischtime, admittime, units = "days"))) |>
    filter(!is.na(stay_days) & stay_days >= 0)
  
  p_duration_density <- ggplot(stay_durations, aes(x = stay_days)) +
    geom_density(fill = "steelblue", alpha = 0.3, color = "steelblue", linewidth = 0.6) +
    theme_bw(base_size = 6) +
    labs(x = "Days", y = "Density")
  ggsave("First_Hospitalization_Duration_Density.pdf", p_duration_density, width = 1.5, height = 1.5)
}

# Demographic summary (separate PDFs; font sizes per your style)
{
  demo_df <- covars |>
    mutate(
      race   = as.factor(race),
      female = factor(female, levels = c(0, 1), labels = c("Male", "Female"))
    )
  demo_df = demo_df[!duplicated(demo_df$subject_id),]
  
  p_age <- ggplot(demo_df, aes(x = age)) +
    geom_density(fill = "steelblue", alpha = 0.3, color = "steelblue", linewidth = 0.6) +
    theme_bw(base_size = 6) +
    labs(x = "Age (years)", y = "Density") +
    theme(
      plot.title   = element_text(size = 6, face = "bold", hjust = 0.5),
      axis.title.x = element_text(size = 7),
      axis.title.y = element_text(size = 7),
      axis.text    = element_text(size = 6)
    )
  ggsave("Age_Distribution_SteelBlue.pdf", plot = p_age, width = 1.5, height = 1.5)
  
  library(scales)
  
  p_race <- demo_df |>
    mutate(race = recode(race,
                         "BLACK/AFRICAN AMERICAN" = "B/AA")) |>
    count(race, name = "n") |>
    mutate(pct = n / sum(n)) |>
    ggplot(aes(x = race, y = n)) +
    geom_col(width = 0.6, fill = "steelblue", color = "white") +
    geom_text(
      aes(label = paste0(percent(pct, accuracy = 1))),
      vjust = 1.3,
      color = "black",
      size = 2.5
    ) +
    theme_bw(base_size = 6) +
    labs(x = "Race", y = "Number of Patients") +
    theme(
      axis.title.x = element_text(size = 7),
      axis.title.y = element_text(size = 7),
      axis.text    = element_text(size = 6),
      axis.text.x = element_text(size = 6, angle = 45, hjust = 1)
    )
  ggsave("Race_Distribution_SteelBlue.pdf", plot = p_race, width = 1.5, height = 1.5)
  
  p_gender <- demo_df |>
    count(female, name = "n") |>
    mutate(pct = n / sum(n)) |>
    ggplot(aes(x = female, y = n)) +
    geom_col(width = 0.6, fill = "steelblue", color = "white") +
    geom_text(aes(label = paste0(percent(pct, accuracy = 1))),
              vjust = 1.3, color = "black", size = 2.5) +
    theme_bw(base_size = 6) +
    labs(x = "Gender", y = "Number of Patients") +
    theme(
      axis.title.x = element_text(size = 7),
      axis.title.y = element_text(size = 7),
      axis.text    = element_text(size = 6)
    )
  ggsave("Gender_Distribution_SteelBlue.pdf", plot = p_gender, width = 1.5, height = 1.5)
}

# Charlson Comorbidity Index (CCI)
{
  covars <- covars %>% mutate(charlson = as.numeric(charlson))
  p_charlson_log <- ggplot(covars, aes(x = charlson)) +
    geom_histogram(binwidth = 1, fill = "steelblue", color = "white") +
    scale_y_continuous(
      trans  = "log10",
      labels = scales::comma_format(),
      breaks = c(1, 10, 100, 1000, 10000)
    ) +
    theme_bw(base_size = 6) +
    labs(x = "Charlson Comorbidity Index (CCI)", y = "Number of Patients (log10 scale)") +
    theme(
      plot.title       = element_text(size = 6, face = "bold", hjust = 0.5),
      axis.title.x     = element_text(size = 7),
      axis.title.y     = element_text(size = 7),
      axis.text        = element_text(size = 6),
      panel.grid.minor = element_blank()
    )
  ggsave("Charlson_Index_Distribution_Log10.pdf", plot = p_charlson_log, width = 2, height = 1.7)
}

# disease numbers
{
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(stringr)
  
  #  1) Create readable names with short labels  #
  
  pretty_names <- c(
    mi      = "Myocardial infarction (mi)",
    chf     = "Congestive heart failure (chf)",
    pvd     = "Peripheral vascular disease (pvd)",
    cevd    = "Cerebrovascular disease (cevd)",
    dementia= "Dementia (dementia)",
    cpd     = "Chronic pulmonary disease (cpd)",
    rheumd  = "Rheumatic disease (rheumd)",
    pud     = "Peptic ulcer disease (pud)",
    mld     = "Mild liver disease (mld)",
    diab    = "Diabetes w/o complications (diab)",
    diabwc  = "Diabetes w/ complications (diabwc)",
    hp      = "Hemiplegia/paraplegia (hp)",
    rend    = "Renal disease (rend)",
    canc    = "Any malignancy (canc)",
    msld    = "Moderate/severe liver disease (msld)",
    metacanc= "Metastatic solid tumor (metacanc)",
    aids    = "AIDS/HIV (aids)"
  )
  
  #  2) Summarize disease counts  #
  
  disease_cols <- names(pretty_names)
  
  cci_counts <- cci_tbl %>%
    summarise(across(all_of(disease_cols), ~sum(.x, na.rm = TRUE))) %>%
    pivot_longer(cols = everything(),
                 names_to = "short",
                 values_to = "Count") %>%
    mutate(
      Comorbidity = pretty_names[short],
      Percent = Count / nrow(cci_tbl)
    ) %>%
    arrange(desc(Percent))
  
  write_csv(cci_counts, "CCI_disease_prevalence_clean.csv")
  
  #  3) Plot with case numbers and percentages  #
  
  p <- ggplot(cci_counts,
              aes(x = reorder(Comorbidity, Percent), y = Percent)) +
    geom_col(fill = "steelblue") +
    geom_text(
      aes(label = Count),
      hjust = -0.1,   # push slightly outside bar
      size = 2.5
    ) +
    coord_flip(clip = "off") +   # allow labels to extend outside plot area
    theme_bw(base_size = 7) +
    labs(
      x = "Comorbidity",
      y = "Patients (%)"
    ) +
    scale_y_continuous(labels = percent) +
    theme(
      plot.margin = margin(r = 30, l = 5, t = 5, b = 5)  # extend right margin
    )
  
  ggsave("CCI_disease_prevalence_plot_pretty.pdf", p, width = 3, height = 3)
}



##### 6 In-hospital death - Active Comparator, First-Exposure–Based Interaction Modeling #####
{
    library(dplyr)
    library(survival)
    library(broom)
    library(stringr)
    library(purrr)
    library(readr)
    
    covars <- covars %>%
      mutate(
        class_race = as.character(race),
        class_race = make.names(race),
        class_race = factor(race)
      )
    multi_class_names <- names(Filter(function(x) length(x) > 1, drug_dict))
    
    if ("race" %in% names(covars) && !"class_race" %in% names(covars)) {
      covars <- covars %>% rename(class_race = race)
    } else if (!"class_race" %in% names(covars)) {
      stop("Neither 'race' nor 'class_race' found in covars.")
    }
    
    fit_class_active_comparator <- function(class_name) {
      message("Processing class: ", class_name)
      
      drugs_in_class <- drug_dict[[class_name]]
      
      class_first <- presc_clean %>%
        filter(drug_lower %in% drugs_in_class) %>%
        group_by(subject_id, hadm_id) %>%
        arrange(start_hr, .by_group = TRUE) %>%
        summarise(
          class_first_hr = suppressWarnings(min(start_hr, na.rm = TRUE)),
          first_drug     = drug_lower[1],
          .groups = "drop"
        ) %>%
        filter(!is.na(class_first_hr) & is.finite(class_first_hr))
      
      if (nrow(class_first) == 0) return(tibble())
      
      base_class <- index_chf %>%
        inner_join(class_first, by = c("subject_id","hadm_id")) %>%
        left_join(outcomes, by = c("subject_id","hadm_id")) %>%
        left_join(covars,   by = c("subject_id","hadm_id"))
      
      base_class <- base_class %>%
        mutate(
          admit_time = as.POSIXct(index_admit),
          disch_time = as.POSIXct(index_discharge),
          t0         = admit_time + class_first_hr * 3600,
          t1         = disch_time,
          time_hr    = as.numeric(difftime(t1, t0, units = "hours"))
        ) %>%
        filter(!is.na(time_hr) & time_hr > 0)
      
      if (nrow(base_class) == 0) return(tibble())
      
      base_class <- base_class %>%
        mutate(
          age_c      = age - mean(age, na.rm = TRUE),
          BMI_c      = BMI - mean(BMI, na.rm = TRUE),
          charlson_c = charlson - mean(charlson, na.rm = TRUE),
          female     = as.factor(female),
          class_race = as.factor(class_race),
          first_drug = factor(first_drug, levels = drugs_in_class)
        )
      
      f_str <- paste0(
        "Surv(time_hr, in_hosp_death) ~ ",
        "first_drug + age_c + female + BMI_c + charlson_c + class_race + ",
        "first_drug:age_c + ",
        "first_drug:female + ",
        "first_drug:BMI_c + ",
        "first_drug:charlson_c + ",
        "first_drug:class_race"
      )
      
      f <- as.formula(f_str)
      
      mod <- try(
        coxph(f, data = base_class, ties = "efron", cluster = hadm_id),
        silent = TRUE
      )
      
      if (inherits(mod, "try-error")) return(tibble())
      
      broom::tidy(mod, exponentiate = TRUE, conf.int = TRUE) %>%
        mutate(
          drug_class = class_name,
          model_type = "active_comparator"
        )
    }
    
    class_results_list <- lapply(multi_class_names, fit_class_active_comparator)
    class_results <- bind_rows(class_results_list)
    
    se_col <- if ("robust.se" %in% names(class_results)) "robust.se" else "std.error"
    
    class_results_clean <- class_results %>%
      mutate(
        se_used = .data[[se_col]],
        
        robust_z = ifelse(!is.na(se_used) & se_used > 0,
                          log(estimate) / se_used,
                          NA_real_),
        
        separation = case_when(
          is.na(se_used) ~ TRUE,
          se_used == 0 ~ TRUE,
          estimate > 20 ~ TRUE,
          estimate < 0.05 ~ TRUE,
          !is.na(robust_z) & abs(robust_z) > 8 ~ TRUE,
          TRUE ~ FALSE
        ),
        
        stability_flag = ifelse(separation, "unstable", "stable"),
        
        sig = ifelse(!separation & !is.na(p.value) & p.value < 0.05, TRUE, FALSE),
        
        # Identify interaction terms
        is_interaction = grepl("^first_drug[^:]*:", term),
        
        # FIX: Extract **variable name**, not coefficient name
        modifier = case_when(
          grepl("age_c", term) ~ "age_c",
          grepl("BMI_c", term) ~ "BMI_c",
          grepl("charlson_c", term) ~ "charlson_c",
          grepl("female", term) ~ "female",
          grepl("class_race", term) ~ "class_race",
          TRUE ~ NA_character_
        ),
        
        # Extract exposure drug name (bumetanide, torsemide, etc.)
        exposure_variable = if_else(
          is_interaction,
          sub("^first_drug([^:]*):.*$", "\\1", term),
          NA_character_
        ),
        
        interaction_effect = case_when(
          is_interaction & sig & estimate < 1 ~ "protective_interaction",
          is_interaction & sig & estimate > 1 ~ "harmful_interaction",
          TRUE ~ "ns"
        )
      ) %>%
      select(-se_used) %>%
      arrange(drug_class, is_interaction, p.value)
    
    reference_drug_list <- lapply(drug_dict, function(x) x[1])
    
    class_results_clean <- class_results_clean %>%
      mutate(
        reference_drug = if_else(
          drug_class %in% names(reference_drug_list),
          unlist(reference_drug_list[drug_class]),
          NA_character_
        )
      )
    
    write_csv(class_results_clean, "cox_active_comparator_interactions_clean.csv")
    class_results_clean
    
  }
  
# plot all
{
    library(ggplot2)
    library(dplyr)
    library(forcats)
    
    # 1. Extract significant interactions, clean labels
    reference_drug_list <- lapply(drug_dict, function(x) x[1])
    
    
    # 2. Extract interactions and apply reference drug
    
    sig_interactions <- class_results_clean %>%
      filter(
        is_interaction == TRUE,
        sig == TRUE,
        stability_flag == "stable"
      ) %>%
      mutate(
        modifier_clean = gsub("_c$", "", modifier),
        
        # lookup reference drug for each class
        reference_drug = reference_drug_list[drug_class] |> unlist(),
        
        interaction_label = paste0(
          exposure_variable, 
          " vs ", reference_drug, 
          " × ", modifier_clean
        ),
        
        interaction_label = fct_reorder(interaction_label, estimate)
      )
    
    sig_interactions$interaction_label = str_replace_all(sig_interactions$interaction_label, 'female1', 'female' )
    # 2. Build forest plot
    p <- ggplot(sig_interactions,
                aes(x = interaction_label,
                    y = estimate,
                    ymin = conf.low,
                    ymax = conf.high,
                    color = interaction_effect)) +
      geom_pointrange(size = 0.9) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
      coord_flip() +
      scale_color_manual(values = c(
        "harmful_interaction" = "firebrick3",
        "protective_interaction" = "steelblue"
      )) +
      theme_bw(base_size = 7) +
      labs(
        x = "",
        y = "Hazard Ratio (Interaction Term)",
        color = "Interaction direction"
      )
    
    # 3. Save automatically
    ggsave("significant_interactions_forestplot_with_comparator.pdf",
           p, width = 5, height = 1.5)
    
  }
  
# plot details continuous
{
    library(dplyr)
    library(ggplot2)
    library(forcats)
    library(purrr)
    library(survival)
    library(survminer)
    
    # 1. pick significant, stable, numeric interactions
    sig_interactions <- class_results_clean %>%
      filter(
        is_interaction == TRUE,
        sig == TRUE,
        stability_flag == "stable"
      ) %>%
      filter(modifier %in% c("age_c", "BMI_c", "charlson_c")) %>%
      mutate(
        modifier_clean = gsub("_c$", "", modifier),
        reference_drug = reference_drug_list[drug_class] |> unlist()
      )
    
    for (i in seq_len(nrow(sig_interactions))) {
      row  <- sig_interactions[i, ]
      drug <- row$exposure_variable
      modifier <- row$modifier
      mod_clean <- row$modifier_clean
      class <- row$drug_class
      ref   <- row$reference_drug
      
      message("Processing: ", drug, " vs ", ref, " × ", mod_clean)
      
      # prepare class dataset (same as you have)
      base_class <- index_chf %>%
        inner_join(
          presc_clean %>%
            filter(drug_lower %in% drug_dict[[class]]) %>%
            group_by(subject_id, hadm_id) %>%
            arrange(start_hr, .by_group = TRUE) %>%
            summarise(
              class_first_hr = min(start_hr, na.rm = TRUE),
              first_drug     = drug_lower[1],
              .groups = "drop"
            ),
          by = c("subject_id","hadm_id")
        ) %>%
        left_join(outcomes, by = c("subject_id","hadm_id")) %>%
        left_join(covars,   by = c("subject_id","hadm_id")) %>%
        mutate(
          race = coalesce(race.x, race.y),
          .keep = "all"
        ) %>%
        select(-race.x, -race.y) %>%      # remove duplicates
        mutate(
          admit_time  = as.POSIXct(index_admit),
          disch_time  = as.POSIXct(index_discharge),
          t0          = admit_time + class_first_hr * 3600,
          t1          = disch_time,
          time_hr     = as.numeric(difftime(t1, t0, units = "hours")),
          age_c       = age - mean(age, na.rm = TRUE),
          BMI_c       = BMI - mean(BMI, na.rm = TRUE),
          charlson_c  = charlson - mean(charlson, na.rm = TRUE)
        ) %>%
        filter(time_hr > 0)
      
      # set reference drug
      {
        # pick the reference drug for this class
        valid_refs <- intersect(as.vector(reference_drug_list), unique(base_class$first_drug))
        valid_refs = as.character(valid_refs)
        if (length(valid_refs) == 0) {
          message("⚠ No valid reference drug found for class ", class, ". Using default reference.")
          ref_drug <- levels(factor(base_class$first_drug))[1]
        } else {
          ref_drug <- valid_refs[1]   # if multiple, pick the first match
        }
        
        base_class$first_drug <- factor(base_class$first_drug)
        base_class$first_drug <- relevel(base_class$first_drug, ref = ref_drug)
        
      }
      
      
      # fit model with the specific modifier interaction
      formula_str <- paste0(
        "Surv(time_hr, in_hosp_death) ~ first_drug + age_c + BMI_c + ",
        "charlson_c + female + race + ",
        "first_drug:", modifier
      )
      mod <- coxph(as.formula(formula_str),
                   data = base_class, ties="efron", cluster=hadm_id)
      
      coef_int <- coef(mod)[paste0("first_drug", drug, ":", modifier)]
      HR_int   <- exp(coef_int)
      
      # choose appropriate x-range
      if (modifier == "BMI_c") {
        modifier_seq_raw <- seq(15, 50, by = 0.5)
        ref_raw          <- 30
        x_lab            <- "BMI"
      } else if (modifier == "age_c") {
        modifier_seq_raw <- seq(20, 90, by = 1)
        ref_raw          <- 70
        x_lab            <- "Age"
      } else if (modifier == "charlson_c") {
        modifier_seq_raw <- seq(0, 20, by = 1)
        ref_raw          <- 5
        x_lab            <- "Charlson Comorbidity Index"
      } else {
        next
      }
      
      delta_raw <- modifier_seq_raw - ref_raw
      hr_curve  <- HR_int ^ delta_raw
      
      df_slope <- data.frame(
        modifier_value = modifier_seq_raw,
        HR             = hr_curve
      )
      
      p1 <- ggplot(df_slope, aes(x = modifier_value, y = HR)) +
        geom_line(size = 1.1, color = "firebrick3") +
        geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
        theme_bw(base_size = 7) +
        labs(
          title = paste0(drug, "\nvs. ", ref),
          subtitle = sprintf("Per +1 unit: HR = %.2f", HR_int),
          x = x_lab,
          y = "Hazard Ratio\n(interaction only)"
        )
      
      ggsave(
        paste0("interaction_only_", drug, "_", mod_clean, "_slope.pdf"),
        p1, width = 2, height = 2
      )
    }
    
  }

# plot details categories
{
  library(dplyr)
  library(ggplot2)
  library(survival)
  library(broom)
  
  # 1) Select ONLY significant, stable categorical interactions
  sig_cat <- class_results_clean %>%
    filter(
      is_interaction == TRUE,
      sig == TRUE,
      stability_flag == "stable",
      modifier %in% c("female", "class_race")
    ) %>%
    mutate(
      reference_drug = reference_drug_list[drug_class] |> unlist()
    )
  
  # 2) Loop over each categorical interaction
  for (i in seq_len(nrow(sig_cat))) {
    
    row_i   <- sig_cat[i, ]
    class   <- row_i$drug_class
    drug    <- row_i$exposure_variable
    ref     <- row_i$reference_drug
    modifier <- row_i$modifier
    int_term <- row_i$term
    cov_level <- sub("^first_drug[^:]*:", "", int_term)
    
    message("Processing: ", class, " | ", drug, " × ", cov_level)
    
    drugs_in_class <- drug_dict[[class]]
    
    # 2a) Identify first exposure to the class
    class_first <- presc_clean %>%
      filter(drug_lower %in% drugs_in_class) %>%
      group_by(subject_id, hadm_id) %>%
      arrange(start_hr, .by_group = TRUE) %>%
      summarise(
        class_first_hr = min(start_hr, na.rm = TRUE),
        first_drug     = drug_lower[1],
        .groups = "drop"
      )
    
    if (nrow(class_first) == 0) next
    
    # 2b) Build merged dataset
    base_class <- index_chf %>%
      inner_join(class_first, by = c("subject_id","hadm_id")) %>%
      left_join(outcomes, by = c("subject_id","hadm_id")) %>%
      left_join(covars,   by = c("subject_id","hadm_id"))
    
    base_class <- base_class %>%
      mutate(
        admit_time = as.POSIXct(index_admit),
        disch_time = as.POSIXct(index_discharge),
        t0         = admit_time + class_first_hr * 3600,
        t1         = disch_time,
        time_hr    = as.numeric(difftime(t1, t0, units = "hours"))
      ) %>%
      filter(!is.na(time_hr) & time_hr > 0)
    
    if (nrow(base_class) == 0) next
    
    # 2c) Fix the duplicate race safely WITHOUT changing covars
    base_class <- base_class %>%
      mutate(
        race_combined = dplyr::coalesce(race.x, race.y),
        class_race    = factor(make.names(as.character(race_combined))),
        age_c         = age - mean(age, na.rm=TRUE),
        BMI_c         = BMI - mean(BMI, na.rm=TRUE),
        charlson_c    = charlson - mean(charlson, na.rm=TRUE),
        female        = factor(female),
        first_drug    = factor(first_drug, levels = drugs_in_class)
      ) %>%
      select(-race.x, -race.y)
    
    # 2d) Set reference drug
    if (!ref %in% levels(base_class$first_drug)) next
    base_class <- base_class %>%
      mutate(first_drug = relevel(first_drug, ref = ref))
    
    # 2e) Fit Cox model with correct categorical interaction
    if (modifier == "female") {
      f_str <- "Surv(time_hr, in_hosp_death) ~ first_drug + age_c + BMI_c + 
                charlson_c + female + class_race + first_drug:female"
    } else {
      f_str <- "Surv(time_hr, in_hosp_death) ~ first_drug + age_c + BMI_c + 
                charlson_c + female + class_race + first_drug:class_race"
    }
    
    mod <- coxph(as.formula(f_str),
                 data = base_class,
                 cluster = hadm_id,
                 ties = "efron")
    
    coefs <- coef(mod)
    vc    <- vcov(mod)
    
    # names we need
    main_term <- cov_level     # example: class_raceOthers or female1
    int_full  <- paste0("first_drug", drug, ":", cov_level)
    
    if (!(main_term %in% names(coefs))) next
    if (!(int_full  %in% names(coefs))) next
    
    # 2f) Compute HRs
    beta_main <- unname(coefs[main_term])
    beta_int  <- unname(coefs[int_full])
    
    var_main  <- vc[main_term, main_term]
    var_int   <- vc[int_full, int_full]
    covar     <- vc[main_term, int_full]
    
    beta_ref  <- beta_main
    beta_drug <- beta_main + beta_int
    
    se_ref  <- sqrt(var_main)
    se_drug <- sqrt(var_main + var_int + 2 * covar)
    
    z <- 1.96
    
    df_plot <- tibble::tibble(
      drug     = c(ref, drug),
      HR       = exp(c(beta_ref, beta_drug)),
      conf.low = exp(c(beta_ref - z * se_ref, beta_drug - z * se_drug)),
      conf.high= exp(c(beta_ref + z * se_ref, beta_drug + z * se_drug))
    )
    
    # 2g) Plot (reference vs exposure drug)
    p_cat <- ggplot(df_plot, aes(x = drug, y = HR)) +
      geom_col(width = 0.6, fill = "steelblue") +
      geom_errorbar(aes(ymin = conf.low, ymax = conf.high),
                    width = 0.2) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
      theme_bw(base_size = 7) +
      labs(
        x = "Drug",
        y = paste0("Hazard Ratio for ", modifier, "\n(Interaction only)")
      ) +
      theme(
        axis.text.x = element_text(size = 6, angle = 45, hjust = 1)
      )
    
    # 2h) Save
    out_name <- paste0(
      "interaction_compare_",
      class, "_", drug, "_", cov_level, ".pdf"
    )
    
    ggsave(out_name, p_cat, width = 1.5, height = 2)
  }
}



##### 7 CCI-stratified subcohort analysis #####
# analysis
{
  # PART 1: helper and multi-drug dictionary
  library(dplyr)
  library(purrr)
  library(survival)
  library(broom)
  library(stringr)
  library(readr)
  library(ggplot2)
  library(forcats)
  
  remove_constant_cols <- function(df) {
    df[, sapply(df, function(x) {
      if (is.factor(x)) length(levels(x)) > 1 else length(unique(x[!is.na(x)])) > 1
    }), drop = FALSE]
  }
  
  drug_dict_multi <- Filter(function(x) length(x) > 1, drug_dict)
  
  # PART 2: detect CCI columns and prepare index
  cci_cols <- cci_tbl %>%
    select(-hadm_id) %>%
    select(where(~ all(.x %in% c(0, 1, NA)))) %>%
    names()
  
  message("CCI columns: ", paste(cci_cols, collapse = ", "))
  
  index_chf_cci <- index_chf %>% left_join(cci_tbl, by = "hadm_id")
  
  # PART 3: loop over CCI subgroups
  for (cci_name in cci_cols) {
    
    message("Running CCI subgroup: ", cci_name)
    
    sub_ids <- index_chf_cci %>%
      filter(.data[[cci_name]] == 1) %>%
      select(subject_id, hadm_id)
    
    if (nrow(sub_ids) == 0) next
    
    index_chf_sub   <- index_chf   %>% semi_join(sub_ids, by = c("subject_id","hadm_id"))
    outcomes_sub    <- outcomes    %>% semi_join(sub_ids, by = c("subject_id","hadm_id"))
    covars_sub      <- covars      %>% semi_join(sub_ids, by = c("subject_id","hadm_id"))
    presc_clean_sub <- presc_clean %>% semi_join(sub_ids, by = c("subject_id","hadm_id"))
    
    if ("race" %in% names(covars_sub) && !"class_race" %in% names(covars_sub)) {
      covars_sub <- covars_sub %>% rename(class_race = race)
    }
    
    # PART 3A: function to fit class-specific active-comparator model
    fit_class_active_comparator_sub <- function(class_name) {
      
      drugs_in_class <- drug_dict_multi[[class_name]]
      
      class_first <- presc_clean_sub %>%
        filter(drug_lower %in% drugs_in_class) %>%
        group_by(subject_id, hadm_id) %>%
        arrange(start_hr, .by_group = TRUE) %>%
        summarise(
          class_first_hr = suppressWarnings(min(start_hr, na.rm = TRUE)),
          first_drug     = drug_lower[1],
          .groups = "drop"
        ) %>%
        filter(!is.na(first_drug), first_drug != "NA") %>%          # exclude NA drugs
        filter(!is.na(class_first_hr), is.finite(class_first_hr))
      
      if (nrow(class_first) == 0) return(tibble())
      
      base_class <- index_chf_sub %>%
        inner_join(class_first, by = c("subject_id","hadm_id")) %>%
        left_join(outcomes_sub, by = c("subject_id","hadm_id")) %>%
        left_join(covars_sub,   by = c("subject_id","hadm_id")) %>%
        mutate(
          admit_time = as.POSIXct(index_admit),
          disch_time = as.POSIXct(index_discharge),
          t0         = admit_time + class_first_hr * 3600,
          t1         = disch_time,
          time_hr    = as.numeric(difftime(t1, t0, units = "hours"))
        ) %>%
        filter(time_hr > 0) %>%
        filter(!is.na(first_drug), first_drug != "NA")
      
      if (nrow(base_class) == 0) return(tibble())
      
      base_class <- base_class %>%
        mutate(
          age_c      = age - mean(age, na.rm = TRUE),
          BMI_c      = BMI - mean(BMI, na.rm = TRUE),
          charlson_c = charlson - mean(charlson, na.rm = TRUE),
          female     = factor(female),
          class_race = factor(class_race),
          first_drug = factor(first_drug, levels = drugs_in_class)
        )
      
      base_class_noconst <- remove_constant_cols(base_class)
      
      covars_possible <- c("age_c","female","BMI_c","charlson_c","class_race")
      covars_to_use <- covars_possible[covars_possible %in% names(base_class_noconst)]
      covars_to_use <- covars_to_use[sapply(covars_to_use, function(v) {
        x <- base_class_noconst[[v]]
        if (is.factor(x)) length(levels(x)) > 1 else TRUE
      })]
      
      interaction_terms <- paste0("first_drug:", covars_to_use)
      
      rhs_terms <- c("first_drug", covars_to_use, interaction_terms)
      formula_str <- paste("Surv(time_hr, in_hosp_death) ~", paste(rhs_terms, collapse = " + "))
      
      mod <- try(
        coxph(as.formula(formula_str), data = base_class_noconst,
              ties = "efron", cluster = hadm_id),
        silent = TRUE
      )
      if (inherits(mod, "try-error")) return(tibble())
      
      broom::tidy(mod, exponentiate = TRUE, conf.int = TRUE) %>%
        mutate(
          drug_class = class_name,
          model_type = paste0("cci_", cci_name)
        )
    }
    
    multi_class_names <- names(drug_dict_multi)
    
    class_results <- multi_class_names %>%
      lapply(fit_class_active_comparator_sub) %>%
      bind_rows()
    
    if (nrow(class_results) == 0) next
    
    se_col <- if ("robust.se" %in% names(class_results)) "robust.se" else "std.error"
    
    # PART 3B: clean and flag unstable interactions
    class_results_clean <- class_results %>%
      mutate(
        se_used = .data[[se_col]],
        robust_z = ifelse(!is.na(se_used) & se_used > 0,
                          log(estimate) / se_used, NA_real_),
        separation = case_when(
          is.na(estimate) ~ TRUE,
          estimate > 20 ~ TRUE,             # unstable HR high
          estimate < 0.05 ~ TRUE,           # unstable HR low
          is.na(se_used) ~ TRUE,
          se_used == 0 ~ TRUE,
          abs(robust_z) > 8 ~ TRUE,
          TRUE ~ FALSE
        ),
        stability_flag = ifelse(separation, "unstable", "stable"),
        sig = ifelse(!separation & !is.na(p.value) & p.value < 0.05, TRUE, FALSE),
        is_interaction = grepl("^first_drug[^:]*:", term),
        exposure_variable = if_else(
          is_interaction,
          sub("^first_drug([^:]*):.*$", "\\1", term),
          NA_character_
        ),
        modifier = if_else(
          is_interaction,
          sub("^first_drug[^:]*:", "", term),
          NA_character_
        ),
        interaction_effect = case_when(
          is_interaction & sig & estimate < 1 ~ "protective_interaction",
          is_interaction & sig & estimate > 1 ~ "harmful_interaction",
          TRUE ~ "ns"
        )
      ) %>%
      filter(!is.na(estimate)) %>%        # drop NA HR rows
      select(-se_used)
    
    # add reference_drug column using first drug in each class
    class_results_clean <- class_results_clean %>%
      rowwise() %>%
      mutate(
        reference_drug = if (!is.na(drug_class) && drug_class %in% names(drug_dict_multi)) {
          drug_dict_multi[[drug_class]][1]
        } else {
          NA_character_
        }
      ) %>%
      ungroup()
    
    outfile <- paste0("cci_", cci_name, "_cox_active_comparator_interactions_clean.csv")
    write_csv(class_results_clean, outfile)
    
    # PART 3C: forest plot data
    sig_interactions <- class_results_clean %>%
      filter(is_interaction, sig, stability_flag == "stable", !is.na(reference_drug)) %>%
      mutate(
        modifier_clean = gsub("_c$", "", modifier),
        interaction_label = paste0(
          exposure_variable, " vs ", reference_drug, " × ", modifier_clean
        )
      )
    
    if (nrow(sig_interactions) > 0) {
      p <- ggplot(sig_interactions,
                  aes(x = fct_reorder(interaction_label, estimate),
                      y = estimate, ymin = conf.low, ymax = conf.high,
                      color = interaction_effect)) +
        geom_pointrange(size = 0.9) +
        geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
        coord_flip() +
        scale_color_manual(values = c(
          "harmful_interaction"   = "firebrick3",
          "protective_interaction" = "steelblue"
        )) +
        theme_bw(base_size = 7) +
        labs(
          x = "",
          y = "Hazard Ratio (Interaction Term)",
          title = paste0("CCI ", cci_name)
        )
      
      ggsave(
        paste0("cci_", cci_name, "_significant_interactions_forestplot.pdf"),
        p, width = 4, height = 1.2
      )
    }
    
    # PART 3D: slope plots for each significant interaction
    for (i in seq_len(nrow(sig_interactions))) {
      
      row_i <- sig_interactions[i, ]
      
      drug      <- row_i$exposure_variable
      modifier  <- row_i$modifier
      mod_clean <- row_i$modifier_clean
      class     <- row_i$drug_class
      ref       <- row_i$reference_drug
      
      drugs_in_class <- drug_dict_multi[[class]]
      
      base_class <- index_chf_sub %>%
        inner_join(
          presc_clean_sub %>%
            filter(drug_lower %in% drugs_in_class) %>%
            group_by(subject_id, hadm_id) %>%
            arrange(start_hr, .by_group = TRUE) %>%
            summarise(
              class_first_hr = min(start_hr, na.rm = TRUE),
              first_drug     = drug_lower[1],
              .groups = "drop"
            ),
          by = c("subject_id","hadm_id")
        ) %>%
        left_join(outcomes_sub, by = c("subject_id","hadm_id")) %>%
        left_join(covars_sub,   by = c("subject_id","hadm_id")) %>%
        mutate(
          admit_time  = as.POSIXct(index_admit),
          disch_time  = as.POSIXct(index_discharge),
          t0          = admit_time + class_first_hr * 3600,
          t1          = disch_time,
          time_hr     = as.numeric(difftime(t1, t0, units = "hours")),
          age_c       = age - mean(age, na.rm = TRUE),
          BMI_c       = BMI - mean(BMI, na.rm = TRUE),
          charlson_c  = charlson - mean(charlson, na.rm = TRUE),
          first_drug  = factor(first_drug, levels = drugs_in_class)
        ) %>%
        filter(time_hr > 0) %>%
        filter(!is.na(first_drug), first_drug != "NA")
      
      base_class_noconst <- remove_constant_cols(base_class)
      
      covars_possible <- c("age_c","female","BMI_c","charlson_c","class_race")
      covars_to_use <- covars_possible[covars_possible %in% names(base_class_noconst)]
      covars_to_use <- covars_to_use[sapply(covars_to_use, function(v) {
        x <- base_class_noconst[[v]]
        if (is.factor(x)) length(levels(x)) > 1 else TRUE
      })]
      
      # check that modifier still valid in this subgroup
      valid_modifier <- modifier %in% covars_to_use &&
        {
          x_mod <- base_class_noconst[[modifier]]
          if (is.factor(x_mod)) length(levels(x_mod)) > 1
          else length(unique(x_mod[!is.na(x_mod)])) > 1
        }
      
      if (!valid_modifier) next
      
      interaction_term <- paste0("first_drug:", modifier)
      rhs_terms <- c("first_drug", covars_to_use, interaction_term)
      
      formula_slope <- paste(
        "Surv(time_hr, in_hosp_death) ~",
        paste(rhs_terms, collapse = " + ")
      )
      
      mod2 <- try(
        coxph(as.formula(formula_slope),
              data = base_class_noconst,
              ties = "efron",
              cluster = hadm_id),
        silent = TRUE
      )
      if (inherits(mod2, "try-error")) next
      
      coef_name <- paste0("first_drug", drug, ":", modifier)
      if (!coef_name %in% names(coef(mod2))) next
      
      coef_int <- coef(mod2)[coef_name]
      if (is.na(coef_int)) next
      
      HR_int <- exp(coef_int)
      if (HR_int > 20 || HR_int < 0.05) next   # skip extreme unstable slopes
      
      if (modifier == "BMI_c") {
        modifier_seq_raw <- seq(15, 50, 0.5)
        ref_raw <- 30
        x_lab <- "BMI"
      } else {
        modifier_seq_raw <- seq(20, 90, 1)
        ref_raw <- 70
        x_lab <- "Age"
      }
      
      delta_raw <- modifier_seq_raw - ref_raw
      hr_curve <- HR_int ^ delta_raw
      
      df_slope <- data.frame(
        modifier_value = modifier_seq_raw,
        HR = hr_curve
      )
      
      p1 <- ggplot(df_slope, aes(modifier_value, HR)) +
        geom_line(size = 1.1, color = "firebrick3") +
        geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
        theme_bw(base_size = 7) +
        labs(
          title = paste0(
            "CCI ", cci_name, "\n",
            drug, " vs ", ref, "\n(",
            mod_clean, " interaction)"
          ),
          subtitle = sprintf("Per +1 unit: HR = %.2f", HR_int),
          x = x_lab,
          y = "HR (interaction only)"
        )
      
      ggsave(
        paste0("cci_", cci_name, "_interaction_only_", drug, "_", mod_clean, "_slope.pdf"),
        p1, width = 2, height = 2
      )
    }
  }
  
}

# summarize
{
  # PART 1: Load libraries
  library(dplyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(tidyr)
  library(ggplot2)
  library(forcats)
  
  # PART 2: Load all CCI CSV outputs and merge
  csv_files <- list.files(
    path = ".",
    pattern = "^cci_.*_cox_active_comparator_interactions_clean\\.csv$",
    full.names = TRUE
  )
  
  if (length(csv_files) == 0) stop("No CCI CSV files found.")
  
  combined_list <- map(csv_files, function(f) {
    cci_group <- str_match(basename(f), "^cci_(.*)_cox")[,2]
    df <- read_csv(f, show_col_types = FALSE)
    df$cci_group <- cci_group
    df
  })
  
  combined_cci <- bind_rows(combined_list)
  
  write_csv(combined_cci, "ALL_CCI_INTERACTIONS.csv")
  
  # PART 3: Summary table — number of interactions per disease
  summary_by_cci <- combined_cci %>%
    filter(is_interaction == TRUE) %>%
    group_by(cci_group) %>%
    summarise(
      n_interactions = n(),
      n_significant = sum(sig == TRUE),
      n_harmful = sum(interaction_effect == "harmful_interaction"),
      n_protective = sum(interaction_effect == "protective_interaction")
    )
  
  write_csv(summary_by_cci, "CCI_SUMMARY_COUNTS.csv")
  
  # PART 4: Heatmap table — which interactions appear in each CCI disease
  {
    modifier_cleaner <- function(x) {
      x <- gsub("_c$", "", x)    # remove _c
      x <- case_when(
        x == "female1" ~ "Female",
        x == "class_raceOthers" ~ "Race Others",
        x == "class_raceWHITE" ~ "Race White",
        TRUE ~ x
      )
      x
    }
    
    #  original data (CSV MUST use original estimate values) 
    heat_data <- combined_cci %>%
      filter(
        is_interaction,
        sig,
        stability_flag == "stable",
        !is.na(estimate)
      ) %>%
      mutate(
        modifier_clean = modifier_cleaner(modifier),
        comparison = paste0(exposure_variable, " vs ", reference_drug)
      ) %>%
      select(cci_group, comparison, modifier_clean, estimate)
    
    #  WRITE CSV WITH RAW HR ESTIMATES (unchanged) 
    heat_data_wide <- heat_data %>%
      pivot_wider(
        names_from = modifier_clean,
        values_from = estimate,
        values_fill = NA
      )
    
    write_csv(heat_data_wide, "CCI_INTERACTION_HEATMAP_ESTIMATES_TABLE.csv")
    
    #  HEATMAP DATA (add compressed log(HR) ONLY for color) 
    heatmap_df <- heat_data %>%
      mutate(
        log_est = log(estimate),
        log_est_comp = sign(log_est) * sqrt(abs(log_est))   # used ONLY for coloring
      )
    
    #  HEATMAP (unchanged structure, improved color scale) 
    ggplot(heatmap_df,
           aes(x = modifier_clean, y = comparison, fill = log_est_comp)) +
      geom_tile(color = "white") +
      scale_fill_gradient2(
        low = "steelblue",
        mid = "white",
        high = "firebrick3",
        midpoint = 0,
        limits = c(-1, 1),       # compress extremes
        oob = scales::squish,
        na.value = "grey90",
        name = "Compressed\nlog(HR)"
      ) +
      theme_bw(base_size = 7) +
      labs(
        title = "Drug–Drug Interaction Effect by Modifier",
        subtitle = "Color shows compressed log(HR); CSV uses raw HR",
        x = "Modifier",
        y = "Drug Comparison"
      ) +
      facet_wrap(~ cci_group, ncol = 3) +
      theme(
        axis.text.x = element_text(size = 6, angle = 45, hjust = 1)
      )
    
    ggsave(
      "CCI_INTERACTION_HEATMAP.pdf",
      width = 5,
      height = 6
    )
    
  }
  {
    modifier_cleaner <- function(x) {
      x <- gsub("_c$", "", x)
      x <- dplyr::case_when(
        x == "female1" ~ "Female",
        x == "class_raceOthers" ~ "Race Others",
        x == "class_raceWHITE" ~ "Race White",
        TRUE ~ x
      )
      x
    }
    
    wrap_comparison_label <- function(txt) {
      txt <- as.character(txt)
      
      # wrap around " vs "
      txt <- gsub(" vs ", " \nvs ", txt, fixed = TRUE)
      
      # optional: wrap long text (>25 chars)
      txt <- stringr::str_wrap(txt, width = 20)
      
      return(txt)
    }
    
    
    heat_data <- combined_cci %>%
      dplyr::filter(
        is_interaction,
        sig,
        stability_flag == "stable",
        !is.na(estimate)
      ) %>%
      dplyr::mutate(
        modifier_clean = modifier_cleaner(modifier),
        comparison = paste0(exposure_variable, " vs ", reference_drug)
      ) %>%
      dplyr::select(cci_group, comparison, modifier_clean, estimate)
    
    heatmap_df <- heat_data %>%
      mutate(
        log_est = log(estimate),
        comparison_wrapped = wrap_comparison_label(comparison),
        y = str_remove_all(comparison, ".* vs "),
        x = str_remove_all(comparison, " vs .*")
      )
    
    # Order panels by y
    comparison_order <- heatmap_df %>%
      distinct(comparison_wrapped, y) %>%
      arrange(y) %>%
      pull(comparison_wrapped)
    
    heatmap_df$comparison_wrapped <- factor(heatmap_df$comparison_wrapped,
                                            levels = comparison_order)
    
    ggplot(
      heatmap_df,
      aes(x = modifier_clean, y = cci_group, fill = log_est)
    ) +
      geom_tile(color = "white") +
      scale_fill_gradient2(
        low = "steelblue",
        mid = "white",
        high = "firebrick3",
        midpoint = 0,
        limits = c(-1, 1),
        oob = scales::squish,
        name = "log(HR)"
      ) +
      facet_wrap(~ comparison_wrapped, ncol = 4, nrow = 6, scales = "free_y") +
      labs(
        title = "Interaction Effects Across CCI Subgroups",
        subtitle = "Each panel = a drug comparison; y = CCI subgroup, x = modifiers",
        x = "Modifier",
        y = "CCI Subgroup"
      ) +
      theme_bw(base_size = 7) +
      theme(
        strip.text = element_text(size = 6, lineheight = 0.9),
        axis.text.x = element_text(size = 6, angle = 45, hjust = 1)
      )
    
    ggsave(
      "CCI_INTERACTION_HEATMAP_faceted_by_comparison.pdf",
      width = 6,
      height = 6
    )
    
  }
  
  
  # PART 5: Summary by drug class across CCI diseases
  summary_by_class <- combined_cci %>%
    filter(is_interaction) %>%
    group_by(drug_class, cci_group) %>%
    summarise(
      significant = sum(sig),
      harmful = sum(interaction_effect == "harmful_interaction"),
      protective = sum(interaction_effect == "protective_interaction"),
      .groups = "drop"
    )
  
  write_csv(summary_by_class, "CCI_BY_DRUG_CLASS.csv")
  
  # PART 6: Identify disease-specific interactions
  disease_specific <- combined_cci %>%
    filter(sig == TRUE, stability_flag == "stable", is_interaction == TRUE) %>%
    mutate(int_name = paste(drug_class, exposure_variable, modifier, sep = "_")) %>%
    count(int_name, cci_group) %>%
    group_by(int_name) %>%
    summarise(
      n_diseases = n(),
      diseases = paste(cci_group, collapse = ", "),
      .groups = "drop"
    ) %>%
    filter(n_diseases == 1)
  
  write_csv(disease_specific, "CCI_DISEASE_SPECIFIC_INTERACTIONS.csv")
  
  # PART 7: Identify interactions consistent across all disease groups
  all_cci <- unique(combined_cci$cci_group)
  
  consistent_interactions <- combined_cci %>%
    filter(sig == TRUE, stability_flag == "stable", is_interaction == TRUE) %>%
    mutate(int_name = paste(drug_class, exposure_variable, modifier, sep = "_")) %>%
    count(int_name, cci_group) %>%
    group_by(int_name) %>%
    summarise(n_diseases = n(), .groups = "drop") %>%
    filter(n_diseases == length(all_cci))
  
  write_csv(consistent_interactions, "CCI_CONSISTENT_INTERACTIONS.csv")
  
  # merge pdfs
  {
    library(pdftools)
    library(stringr)
    library(tibble)
    library(dplyr)
    library(purrr)
    
    slope_dir <- "."   # folder containing PDFs
    
    all_pdfs <- list.files(
      slope_dir,
      pattern = "_slope\\.pdf$",
      full.names = TRUE
    )
    
    # Parse filenames:
    parse_filename <- function(path) {
      file <- basename(path)
      
      # pattern: cci_canc_interaction_only_bumetanide_BMI_slope.pdf
      m <- str_match(
        file,
        "cci_([^_]+)_interaction_only_([^_]+)_([^_]+)_slope\\.pdf"
      )
      
      tibble(
        file = path,
        cci_group = m[,2],
        drug = m[,3],
        modifier = m[,4]
      )
    }
    
    pdf_info <- map_dfr(all_pdfs, parse_filename) %>%
      filter(!is.na(drug), !is.na(modifier))
    
    # Unique groups
    groups <- pdf_info %>% distinct(drug, modifier)
    
    # Create output folder
    outdir <- "MERGED_SLOPE_PLOTS"
    dir.create(outdir, showWarnings = FALSE)
    
    # Merge for each unique drug × modifier
    for (i in seq_len(nrow(groups))) {
      
      g <- groups[i, ]
      group_files <- pdf_info %>%
        filter(drug == g$drug, modifier == g$modifier) %>%
        pull(file)
      
      if (length(group_files) == 0) next
      
      message("Merging: ", g$drug, " × ", g$modifier)
      
      # Read all PDFs as lists of pages
      pdf_pages <- lapply(group_files, pdf_text)
      
      # Flatten pages into one vector
      merged_text <- unlist(pdf_pages)
      
      # Combine into one PDF (vector of pages)
      outfile <- file.path(
        outdir,
        paste0("merged_", g$drug, "_", g$modifier, "_slope.pdf")
      )
      
      # Reconstruct PDF using pdf_combine
      pdf_combine(group_files, output = outfile)
    }
    
    message("Done! Check folder: ", outdir)
    
  }
}

