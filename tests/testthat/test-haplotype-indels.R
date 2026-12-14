# T18b: pairwise haplotype alignment and indel-aware window coordinates

test_that("pairwise haplotype calling keeps the MSA golden variants", {
  ref <- "ACGTTGCAAGCTTGCATGCAT"
  sub <- paste0(substr(ref, 1, 4), "A", substr(ref, 6, 22))
  del <- paste0(substr(ref, 1, 7), substr(ref, 11, 22))
  ins <- paste0(substr(ref, 1, 13), "CC", substr(ref, 14, 22))
  hp <- haplotypes_from_alignment(
    c(ref = ref, sub = sub, del = del, ins = ins),
    chrom = "GENE"
  )
  got <- as.data.frame(hp$haplotypes)
  expect_equal(nrow(got), 3L)
  expect_equal(got$haplotype, c("sub", "del", "ins"))
  expect_equal(got$pos, c(5L, 7L, 13L))
  expect_equal(got$ref, c("T", "CAAG", "T"))
  expect_equal(got$alt, c("A", "C", "TCC"))
  expect_s4_class(hp$alignment, "DNAMultipleAlignment")
  expect_equal(nrow(hp$alignment), 4L)
})

test_that("a haplotype with two indels keeps snp_i on the target base", {
  w <- paste0(
    "ATCGGTTACGATCCGATGCATAGCGTTACGATCGTAGCTAGCGATCG",
    "TTACGATCGTAGCTAGCGATCGTTACGATCGTAGCTAGCGATCGAT",
    "CGTTACGATCGTAGCTAGCGATCGATCGTTACGATCGTAGCTAG"
  )
  p <- 60L
  ref_base <- substr(w, p, p)
  alt_base <- setdiff(c("A", "C", "G", "T"), ref_base)[1L]
  genome <- Biostrings::DNAStringSet(c(Chr1 = w))
  al <- data.frame(
    allele = "alt1", chrom = "Chr1", pos = p,
    ref = ref_base, alt = alt_base, role = "alt",
    stringsAsFactors = FALSE
  )
  # two indels in the window, one upstream of the target: a 2 bp insertion at
  # p-20 and a 1 bp deletion at p+10
  ins_pos <- p - 20L
  ins_ref <- substr(w, ins_pos, ins_pos)
  ins_alt <- paste0(ins_ref, "GG")
  del_pos <- p + 10L
  del_ref <- substr(w, del_pos, del_pos + 1L)
  del_alt <- substr(del_ref, 1L, 1L)
  haps <- data.frame(
    haplotype = "alt1", freq = NA_real_, chrom = "Chr1",
    pos = c(ins_pos, del_pos),
    ref = c(ins_ref, del_ref), alt = c(ins_alt, del_alt),
    stringsAsFactors = FALSE
  )
  win <- tidymarkers:::system_haplotype_windows(
    genome, al, tibble::tibble(chrom = "Chr1", pos = p), 150L, haps
  )[["Chr1:60"]]
  s <- win$seq[["alt1"]]
  at <- win$snp_i[["alt1"]]
  expect_equal(substr(s, at, at), alt_base)
  expected <- paste0(
    substr(w, 1L, ins_pos), "GG",
    substr(w, ins_pos + 1L, p - 1L), alt_base,
    substr(w, p + 1L, del_pos), substr(w, del_pos + 2L, nchar(w))
  )
  expect_equal(s, expected)
  expect_equal(at, p + 2L)
})

test_that("an indel-only difference in the amplicon separates haplotypes", {
  block <- matrix(
    c(NA, 90L, 87L, 90L, NA, NA),
    nrow = 3L,
    dimnames = list(c("a", "b", "c"), c("REF", "ALT"))
  )
  sep <- tidymarkers:::system_block_separation(block, "b", "kasp")
  expect_true(sep$separates)
})
