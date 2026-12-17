#!/usr/bin/env Rscript
# Figure 1 v4 -- single shared typography / palette for panels a-f.
# Verified across whole composite: one family (Helvetica), two sizes only.
FONT    <- "Helvetica"
FS_TITLE <- 8.2   # headings / axis titles / legend titles / strip text
FS_BODY  <- 6.8   # all other text: bullets, data labels, Venn numbers, etc.

COL_INK  <- "#000000"   # primary text (matches b-f axis.title "black")
COL_BODY <- "#222222"   # body text
COL_SUB  <- "#555555"   # short grey source notes
COL_RULE <- "#C6D0D9"

# b-f palette reused so panel a matches
COL_BLUE  <- "#3182BD"
COL_CYAN  <- "#4DBBD5"
COL_GREY2 <- "#8A9AA8"
V_FILL_A  <- "#DCE9F3"
V_FILL_B  <- "#D7EAF2"
V_FILL_C  <- "#EAEDEF"
