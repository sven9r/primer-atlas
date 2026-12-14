source("R/coi_heatmap_export.R")
stopifnot(all(coi_heatmap_number(c(139.95000000000002,139.94999999999999)) == 140),
          coi_heatmap_number(139.94999) == 139.9)
data <- data.frame(order = c("B","A","B"), pair_id = c("second","second","first"),
  pair_median_penalty=c(139.95, NA, 0), n_templates=c(10L, 3L, 30L),
  n_pair_scorable=c(9L, 0L, 30L), pair_scorable_fraction=c(.9, 0, 1))
choices <- setNames(c("first","second"), c("A & B","=custom <name>"))
v <- coi_heatmap_view(data, rev(choices), choices, "test-001")
stopifnot(is.null(coi_heatmap_view(data, character(), choices, "test-001")),
          identical(v$cells$pair_id, c("second","first","second","first")),
          identical(v$cells$state, c("unscorable","absent","scored","scored")),
          identical(v$cells$order, c("A","A","B","B")),
          identical(v$cells$pair_median_penalty[4],0),
          is.na(v$cells$n_templates[2]))
svg <- coi_heatmap_svg(v)
doc <- xml2::read_xml(svg)
nodes <- xml2::xml_find_all(doc,"//*[@data-pair]")
stopifnot(length(nodes)==4,
          identical(xml2::xml_attr(nodes,"data-pair"),v$cells$pair_id),
          grepl("A &amp; B",svg,fixed=TRUE),grepl("&lt;name&gt;",svg,fixed=TRUE),
          !grepl("<script|onclick|<image|href=",svg))
tmp <- tempfile(fileext = ".csv")
coi_heatmap_csv(v,tmp)
out <- read.csv(tmp,stringsAsFactors=FALSE)
stopifnot(identical(out$pair_id,v$cells$pair_id),out$pair_label[1]=="'=custom <name>",
          out$n_pair_scorable[1]==0L,is.na(out$n_templates[2]),out$n_templates[4]==30L)
unlink(tmp)
stopifnot(inherits(try(coi_heatmap_view(rbind(data,data[1,]),choices,choices,"x"),silent=TRUE),"try-error"))
message("Heatmap export order, missing states, labels and denominators passed.")
