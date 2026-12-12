# xenium/T0/output-XETG00279__0078011__B3__20260211__182948 — Block B3 (T0)
# xenium/T0/output-XETG00279__0078018__C3__20260211__182947 — Block C3 (T0)
# xenium/20260513__172829__jw_batch2/ — Batch 2 (cassettes 0102913, 0102917)
# xenium/20260515__160744__jw_batch3/ — Batch 3 (cassettes 0103076, 0103350)

# Timepoint	Section	Cells	Median genes/cell	Median tx/cell
# T0	B3 (0078011)	318,320	44	148
# T0	C3 (0078018)	426,526	57	198
# T1	0102917 (batch 2)	34,478	86	289
# T2	0102913 (batch 2)	122,202	70	170
# T3	0103076 (batch 3)	273,156	25	42
# T3	0103350 (batch 3)	201,503	36	71

# create the samplesheet with 6 rows and following columns:
# sample: T0-0078011, T0-0078018, T1-0102917, T2-0102913, T3-0103076, T3-0103350
# data_directory:
# expression_profile: leave blank
# patient: XETG00279
# year_born: 1979
# gender: male
# timepoint: T0, T1, T2 or T3
# timepoint_date: 2022-11, 2024-06, 2025-01, 2025-04
# sample_type: resection, re-resection, biopsy, resection

ss <- data.frame(
  sample = c("T0-0078011", "T0-0078018", "T1-0102917", "T2-0102913", "T3-0103076", "T3-0103350"),
  data_directory = c("/local/projects-t3/fertig_staple/osteosarc/xenium/T0/output-XETG00279__0078011__B3__20260211__182948",
                     "/local/projects-t3/fertig_staple/osteosarc/xenium/T0/output-XETG00279__0078018__C3__20260211__182947",
                     "/local/projects-t3/fertig_staple/osteosarc/xenium/20260513__172829__jw_batch2/output-XETG00279__0102917__Region_1__20260513__172840",
                     "/local/projects-t3/fertig_staple/osteosarc/xenium/20260513__172829__jw_batch2/output-XETG00279__0102913__Region_1__20260513__172841",
                     "/local/projects-t3/fertig_staple/osteosarc/xenium/20260515__160744__jw_batch3/output-XETG00279__0103076__Region_1__20260515__160758",
                     "/local/projects-t3/fertig_staple/osteosarc/xenium/20260515__160744__jw_batch3/output-XETG00279__0103350__Region_1__20260515__160758"),
  expression_profile = c("", "", "", "", "", ""),
  patient = rep("XETG00279", 6),
  year_born = rep(1979, 6),
  gender = rep("male", 6),
  timepoint = c("T0", "T0", "T1", "T2", "T3", "T3"),
  timepoint_date = c("2022-11", "2022-11", "2024-06", "2025-01", "2025-04", "2025-04"),
  sample_type = c("resection", "resection", "re-resection", "biopsy", "resection", "resection")
)

write.csv(ss, file = "samplesheet.csv", row.names = FALSE)

