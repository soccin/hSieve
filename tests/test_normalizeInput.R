#
# Unit tests of scripts/normalizeInput.R on made-up files. Run them with
# tests/run.sh. Files go to R's own temporary folder in TMPDIR.
#

source("../scripts/normalizeInput.R")

new_dir <- function() {
    d <- path(tempfile("case_"))
    dir_create(d)
    path_real(d)
}

# Write made-up FASTQ files, given relative to d
fastq <- function(d, files, text = c("@r1", "ACGT", "+", "IIII")) {
    walk(path(d, files), \(f) {
        dir_create(path_dir(f))
        con <- gzfile(f, "wt")
        writeLines(text, con)
        close(con)
    })
}
pair <- function(stem) str_c(stem, c("_R1_001", "_R2_001"), ".fastq.gz")

sheet <- function(d, lines, sep = "\n") {
    f <- path(d, "sheet")
    cat(str_c(lines, sep, collapse = ""), file = f)
    f
}
bic <- function(sample, run, dir, type = "PE") {
    str_c("_1", sample, run, dir, type, sep = "\t")
}
norm <- function(d, lines, ...) normalize_input(sheet(d, lines, ...), base = d)

test_that("the three formats give the same units", {
    d <- new_dir()
    fastq(d, c(pair("a/S1_S1_L001"), pair("a/S1_S1_L002"), pair("b/S2_S2_L001")))
    from_bic <- norm(d, c(bic("S1", "RUN1", path(d, "a")), bic("S2", "RUN1", path(d, "b"))))
    from_dir <- norm(d, c("sample,fastq_dir", "S1,a", "S2,b"))
    from_file <- norm(d, c("sample,fastq", "S1,a/S1_S1_L001_R1_001.fastq.gz",
        "S1,a/S1_S1_L002_R1_001.fastq.gz", "S2,b/S2_S2_L001_R1_001.fastq.gz"))
    expect_equal(from_dir, from_bic)
    expect_equal(from_file, from_bic)
    expect_equal(nrow(from_bic), 3)
    expect_equal(from_bic$out_1, path_file(from_bic$fastq_1))
    expect_equal(from_bic$out_2, path_file(from_bic$fastq_2))
    expect_equal(names(from_bic),
        c("sample", "fastq_1", "fastq_2", "out_1", "out_2", "bytes"))
    expect_equal(from_bic$bytes[1],
        sum(file.size(from_bic$fastq_1[1], from_bic$fastq_2[1])))
})

test_that("line ends, a byte order mark, blank lines, and quotes are accepted", {
    d <- new_dir()
    fastq(d, pair("a,b/S1"))
    units <- norm(d, c("\ufeffsample,fastq_dir", "S1,\"a,b\"", "", ","), sep = "\r\n")
    expect_equal(units$out_1, "S1_R1_001.fastq.gz")
})

test_that("directories are searched below links and nested folders", {
    d <- new_dir()
    fastq(d, c(pair("real/x/S1_L001"), pair("real/x/y/S1_L002")))
    dir_create(path(d, "sheet_dir"))
    link_create(path(d, "real"), path(d, "sheet_dir", "link"))
    units <- norm(d, c("sample,fastq_dir", "S1,sheet_dir"))
    expect_equal(units$out_1, c("S1_L001_R1_001.fastq.gz", "S1_L002_R1_001.fastq.gz"))
})

test_that("the size is that of the file behind a link", {
    d <- new_dir()
    fastq(d, pair("a/S1"), text = rep(c("@r1", "ACGT", "+", "IIII"), 5000))
    dir_create(path(d, "links"))
    walk(pair("S1"), \(f) link_create(path(d, "a", f), path(d, "links", f)))
    units <- norm(d, c("sample,fastq_dir", "S1,links"))
    expect_equal(units$bytes, sum(file.size(path(d, "a", pair("S1")))))
    expect_equal(units$fastq_1, as.character(path(d, "links", "S1_R1_001.fastq.gz")))
})

test_that("only the read token at the end of a name is renamed", {
    expect_equal(r2_name("S_R1_x_S1_L001_R1_001.fastq.gz"), "S_R1_x_S1_L001_R2_001.fastq.gz")
    expect_equal(r2_name("S.R1.x.R1.fastq.gz"), "S.R1.x.R2.fastq.gz")
    expect_equal(r2_name("S_R1.fastq.gz"), "S_R2.fastq.gz")
    expect_equal(r2_name("S.R1.trimmed.fastq.gz"), "S.R2.trimmed.fastq.gz")
    expect_equal(r2_name("S_R1_001.fq.gz"), "S_R2_001.fq.gz")
    expect_equal(r2_name("S_R1_x_R2_001.fastq.gz"), NA_character_)
    expect_equal(r2_name("S_1.fastq.gz"), NA_character_)
    expect_equal(read_of(c("S_R1_x_R2_001.fastq.gz", "S_I1_001.fastq.gz")), c("2", NA))
})

test_that("a folder named R1 and a sample named R1 are not touched", {
    d <- new_dir()
    fastq(d, pair("X_R1_001/R1_S1_L001"))
    units <- norm(d, c("sample,fastq_dir", "R1,X_R1_001"))
    expect_equal(units$fastq_2,
        as.character(path(d, "X_R1_001", "R1_S1_L001_R2_001.fastq.gz")))
})

test_that("index reads are left out", {
    d <- new_dir()
    fastq(d, c(pair("a/S1_L001"), "a/S1_L001_I1_001.fastq.gz"))
    expect_equal(nrow(norm(d, c("sample,fastq_dir", "S1,a"))), 1)
})

test_that("fastq_2 is used when given and worked out when empty", {
    d <- new_dir()
    fastq(d, c("a/one.fastq.gz", "a/two.fastq.gz", pair("a/S2")))
    units <- norm(d, c("sample,fastq,fastq_2", "S1,a/one.fastq.gz,a/two.fastq.gz",
        "S2,a/S2_R1_001.fastq.gz,"))
    expect_equal(units$out_2, c("two.fastq.gz", "S2_R2_001.fastq.gz"))
    expect_error(norm(d, c("sample,fastq", "S1,a/one.fastq.gz")), "cannot work out the R2")
})

test_that("pairs with the same name get the run or folder as a tag", {
    d <- new_dir()
    fastq(d, c(pair("r1/Sample_S1/S1"), pair("r2/Sample_S1/S1"), pair("r2/Sample_S1/S1_L2")))
    units <- norm(d, c(bic("S1", "RUN_A", path(d, "r1")), bic("S1", "RUN_B", path(d, "r2"))))
    expect_setequal(units$out_1, c("RUN_A__S1_R1_001.fastq.gz",
        "RUN_B__S1_R1_001.fastq.gz", "S1_L2_R1_001.fastq.gz"))
    expect_setequal(units$out_2, c("RUN_A__S1_R2_001.fastq.gz",
        "RUN_B__S1_R2_001.fastq.gz", "S1_L2_R2_001.fastq.gz"))

    units <- norm(d, c("sample,fastq_dir", "S1,r1", "S1,r2"))
    expect_setequal(units$out_1, c("r1__S1_R1_001.fastq.gz",
        "r2__S1_R1_001.fastq.gz", "S1_L2_R1_001.fastq.gz"))
})

test_that("the same run twice falls back to the folder", {
    d <- new_dir()
    fastq(d, c(pair("r1/S1"), pair("r2/S1")))
    units <- norm(d, c(bic("S1", "RUN", path(d, "r1")), bic("S1", "RUN", path(d, "r2"))))
    expect_setequal(units$out_1, c("r1__S1_R1_001.fastq.gz", "r2__S1_R1_001.fastq.gz"))
})

test_that("folders that differ only together are joined", {
    d <- new_dir()
    fastq(d, c(pair("A/x/S1"), pair("A/y/S1"), pair("B/x/S1")))
    units <- norm(d, c("sample,fastq_dir", "S1,A", "S1,B"))
    expect_setequal(units$out_1, str_c(c("A_x", "A_y", "B_x"), "__S1_R1_001.fastq.gz"))
})

test_that("pairs that share only the R2 name get the R2 folder as a tag", {
    d <- new_dir()
    fastq(d, c("a/x.fastq.gz", "a/y.fastq.gz", "b/r2.fastq.gz", "c/r2.fastq.gz"))
    units <- norm(d, c("sample,fastq,fastq_2", "S1,a/x.fastq.gz,b/r2.fastq.gz",
        "S1,a/y.fastq.gz,c/r2.fastq.gz"))
    expect_equal(units$out_1, c("b__x.fastq.gz", "c__y.fastq.gz"))
    expect_equal(units$out_2, c("b__r2.fastq.gz", "c__r2.fastq.gz"))
})

test_that("the same name in two samples needs no tag", {
    d <- new_dir()
    fastq(d, c(pair("a/x"), pair("b/x")))
    units <- norm(d, c("sample,fastq_dir", "S1,a", "S2,b"))
    expect_equal(units$out_1, rep("x_R1_001.fastq.gz", 2))
})

test_that("bad sheets are refused", {
    d <- new_dir()
    fastq(d, pair("a/S1"))
    expect_error(norm(d, bic("S1", "RUN", path(d, "a"), "SE")), "type is 'SE'")
    expect_error(norm(d, str_c("_1", "S1", "RUN", "a", sep = "\t")), "4 columns")
    expect_error(norm(d, c("name,fastq_dir", "S1,a")), "unknown header: name,fastq_dir")
    expect_error(norm(d, c("sample,fastq_dir,lane", "S1,a,1")), "must be one of")
    expect_error(norm(d, "just words"), "must be one of")
    expect_error(norm(d, c("sample,fastq_dir")), "no samples")
    expect_error(norm(d, ""), "empty sample sheet")
    expect_error(norm(d, c("sample,fastq_dir", "S1,a,b")), "expected 2 columns")
    expect_error(norm(d, c("sample,fastq_dir", "S1,")), "no FASTQ given")
    expect_error(norm(d, c("sample,fastq_dir", "S 1,a")), "bad sample name 'S 1'")
    expect_error(norm(d, c("sample,fastq_dir", "../S1,a")), "bad sample name")
})

test_that("bad directories are refused", {
    d <- new_dir()
    dir_create(path(d, "empty"))
    fastq(d, c(pair("a/S1"), "orphan/S1_R2_001.fastq.gz", pair("orphan/S2"),
        "odd/S1_R1_trimmed.fastq.gz"))
    expect_error(norm(d, c("sample,fastq_dir", "S1,empty")), "no R1 FASTQ")
    expect_error(norm(d, c("sample,fastq_dir", "S1,nowhere")), "no such directory")
    expect_error(norm(d, c("sample,fastq_dir", "S1,orphan")), "R2 without an R1")
    expect_error(norm(d, c("sample,fastq_dir", "S1,odd")), "cannot tell which read")
    # every bad row is reported
    expect_error(norm(d, c("sample,fastq_dir", "S1,empty", "S2,nowhere")),
        "row 1.*row 2")
})

test_that("bad files are refused", {
    d <- new_dir()
    fastq(d, c(pair("a/S1"), "a/S3_R1_001.fastq.gz", pair("a/S 4")))
    expect_error(norm(d, c("sample,fastq", "S3,a/S3_R1_001.fastq.gz")),
        "no such file: .*S3_R2_001")
    expect_error(norm(d, c("sample,fastq", "S4,a/S 4_R1_001.fastq.gz")), "bad file name")

    dir_create(path(d, "b"))
    file_create(path(d, "b", pair("S1")))
    expect_error(norm(d, c("sample,fastq_dir", "S1,b")), "empty, or not a gzipped FASTQ")
    fastq(d, pair("c/S1"), text = character())
    expect_error(norm(d, c("sample,fastq_dir", "S1,c")), "empty, or not a gzipped FASTQ")
})

test_that("a FASTQ used twice is refused", {
    d <- new_dir()
    fastq(d, pair("a/S1"))
    dir_create(path(d, "links"))
    walk(pair("S1"), \(f) link_create(path(d, "a", f), path(d, "links", f)))
    twice <- "used more than once"
    expect_error(norm(d, c("sample,fastq_dir", "S1,a", "S1,a")), twice)
    expect_error(norm(d, c("sample,fastq_dir", "S1,a", "S2,a")), twice)
    expect_error(norm(d, c("sample,fastq_dir", "S1,a", "S2,links")), twice)
    r1 <- "a/S1_R1_001.fastq.gz"
    expect_error(norm(d, c("sample,fastq,fastq_2", str_c("S1", r1, r1, sep = ","))), twice)
})

test_that("the genome must be a hybrid with a complete index", {
    d <- new_dir()
    genome <- function(name, contigs, indexed = contigs) {
        fai <- path(d, str_c(name, ".fai"))
        index <- path(d, name)
        write_lines(str_c(contigs, "\t100\t0\t60\t61"), fai)
        file_create(str_c(index, c(".amb", ".bwt", ".pac", ".sa")))
        write_lines(c("200 2 11", rbind(str_c("0 ", indexed, " (null)"), "0 100 0")),
            str_c(index, ".ann"))
        \() check_genome(fai, index, "MM39_")
    }
    expect_no_error(genome("ok", c("chr1", "MM39_chr1"))())
    expect_error(genome("human", c("chr1", "chr2"))(), "no contig .* starts with MM39_")
    expect_error(genome("mouse", c("MM39_chr1", "MM39_chr2"))(), "every contig")
    expect_error(genome("mixed", c("chr1", "MM39_chr1"), c("chr1", "MM10_chr1"))(),
        "same contigs")
    expect_error(check_genome(path(d, "ok.fai"), path(d, "none"), "MM39_"),
        "genome file not found")
})
