##' @title convert CLPP to coloc posteriors
##' @param clPP CLPP value
##' @param p1 prior probability a SNP is associated with trait 1, default 1e-4
##' @param p2 prior probability a SNP is associated with trait 2, default 1e-4
##' @param p12 prior probability a SNP is associated with both traits, default 5e-6
##' @param alpha1 size of credible set 1 (the sum of PP associated with variants in the credible set)
##' @param alpha2 size of credible set 2
##' @param h4_only set TRUE if you only want PP.H4 returned
##' @return a named vector containing the posterior probabilities of H3 and H4
##' @export 
##' @author Jeffrey Pullin, Chris Wallace
clPP_to_coloc <- function(clPP, alpha1, alpha2, p1=1e-4, p2=1e-4, p12=5e-6, h4_only=FALSE) {
    stopifnot("p1, p2, p12 must be probabilities"=is_prob(p1) && is_prob(p2) && is_prob(p12))
    stopifnot("clPP must be in [0,1]"=is_prob(clPP))
    stopifnot("alpha1, alpha2 must be in [0,1]"=is_prob(alpha1) && is_prob(alpha2))
    pr_h4 <- p12 * clPP / ((p12 - p1*p2) * clPP + p1*p2 * (alpha1 * alpha2))
    if(!h4_only)
        return(c(PP.H3=1-pr_h4, PP.H4=pr_h4))
    pr_h4
}

##' An approximation to coloc using only information from fine-mapped credible sets.
##'
##' A credible set should be passed in the form of a list, data.frame,
##' or equivalent tabular object containing at least two equal-length
##' vectors.  The object should contain at a minimim
##'
##' - snp: a character vector of snp identifiers
##' - PP: a numeric vector of posterior probabilities
##'
##' Each cs may additionally contain a column
##'
##' - beta: the estimated per allele effect of the snp on the trait
##'
##' SNPs are matched across the two sets by exact string equality of
##' \code{snp}, so both sets must use the same identifiers. The query
##' functions use GRCh38 \code{chr_pos_ref_alt} identifiers (e.g.
##' \code{"6_100_A_G"}), and \code{beta} is then the effect of the alt
##' allele. A SNP whose alleles are written the other way round in one
##' set does not match.
##'
##' PP.H4 here is conditional on H3 or H4 (both traits have a causal
##' variant in the region); hypotheses H0-H2 are not considered, so it
##' is not comparable to the PP.H4 of \code{coloc.abf} for weak
##' signals. With complete credible sets it reproduces
##' \code{coloc.abf}'s PP.H4 / (PP.H3 + PP.H4). The \code{alpha1 *
##' alpha2} term in \code{clPP_to_coloc} renormalises each set to sum
##' 1, which is fine for 95\% sets but not for fragments of a set, so
##' sets whose PPs sum to less than \code{min_alpha} give NA with a
##' warning.
##'
##' If both sets contain beta, the result also includes
##' "freq_sign_agree", the proportion of shared snps with informative
##' (non-NA, non-zero) betas in both sets whose effect directions
##' agree, and "freq_sign_agree_weighted", the same weighted by
##' \code{PP.x * PP.y}. A value of 1 (0) supports "higher gene
##' expression associates with higher (lower) disease risk".
##'
##' @param cs1 credible set 1
##' @param cs2 credible set 2
##' @param p1 prior probability a SNP is associated with trait 1, default 1e-4
##' @param p2 prior probability a SNP is associated with trait 2, default 1e-4
##' @param p12 prior probability a SNP is associated with both traits,
##'     default 5e-6 (note: \code{coloc.abf} uses 1e-5)
##' @param min_alpha smallest sum of PPs accepted for either set, default 0.5
##' @return a named vector containing the number of SNPs found in each
##'     credible set (nsnps1, nsnps2), the number in both credible
##'     sets (nsnps_int), the posterior probabilities of H3 and H4
##'     (PP.H3 and PP.H4; NA if the sets share no SNP or a set is
##'     below \code{min_alpha}) and the sign agreement
##'     (freq_sign_agree, freq_sign_agree_weighted; NA without betas)
##' @export
##' @author Jeffrey Pullin, Chris Wallace
##' @examples
##' cs1 <- data.frame(snp=c("s1","s2"), PP=c(0.05,0.9))
##' cs2 <- data.frame(snp=c("s1","s2","s3"), PP=c(0.1,0.8,0.05))
##' coloc_pip(cs1,cs2)
coloc_pip <- function(cs1, cs2, p1=1e-4, p2=1e-4, p12=5e-6, min_alpha=0.5) {
    check_PP(cs1)
    check_PP(cs2)
    stopifnot("p1, p2, p12 must be probabilities"=is_prob(p1) && is_prob(p2) && is_prob(p12))
    alpha1 <- min(sum(cs1$PP), 1)
    alpha2 <- min(sum(cs2$PP), 1)

    if("beta" %in% names(cs1) && "beta" %in% names(cs2)) {
        cs1 <- as.data.frame(cs1)[c("snp","PP","beta")]
        cs2 <- as.data.frame(cs2)[c("snp","PP","beta")]
    } else {
        cs1 <- as.data.frame(cs1)[c("snp","PP")]
        cs2 <- as.data.frame(cs2)[c("snp","PP")]
    }

    m <- merge(cs1,cs2,by="snp")
    if (alpha1 < min_alpha || alpha2 < min_alpha) {
        warning(sprintf("credible set PP sums %.3g, %.3g: below min_alpha %.3g, PP.H4 is NA",
                        alpha1, alpha2, min_alpha))
        pr_h4 <- NA_real_
    } else if (!nrow(m)) {
        pr_h4 <- NA_real_
    } else {
        clPP <- sum(m$PP.x * m$PP.y)
        pr_h4 <- clPP_to_coloc(clPP=clPP, p1=p1, p2=p2, p12=p12, alpha1=alpha1, alpha2=alpha2, h4_only=TRUE)
    }
    ret <- c(nsnps1=nrow(cs1), nsnps2=nrow(cs2), nsnps_int=nrow(m), PP.H3=1-pr_h4, PP.H4=pr_h4,
             freq_sign_agree=NA_real_, freq_sign_agree_weighted=NA_real_)
    if (all(c("beta.x","beta.y") %in% names(m))) {
        ok <- !is.na(m$beta.x) & !is.na(m$beta.y) & m$beta.x != 0 & m$beta.y != 0
        if (any(ok)) {
            agree <- sign(m$beta.x[ok]) == sign(m$beta.y[ok])
            w <- m$PP.x[ok] * m$PP.y[ok]
            ret["freq_sign_agree"] <- mean(agree)
            ret["freq_sign_agree_weighted"] <- if (sum(w) > 0) sum(w * agree) / sum(w) else NA_real_
        }
    }
    ret
}

## Tolerance on a credible set's PP sum, for PPs read from parquet or text.
PP_SUM_TOL <- 1e-6

check_PP <- function(cs) {
    nm <- names(cs)
    if(!all(c("snp","PP") %in% nm))
        stop("credible set must include snp and PP")
    if(!is.character(cs$snp))
        stop("snp must be a character vector")
    if(any(duplicated(cs$snp)))
        stop("duplicated snps")
    if(!is.numeric(cs$PP))
        stop("PP must be a numeric vector")
    if(length(cs$PP) != length(cs$snp))
        stop("PP and snp should be equal length")
    if(anyNA(cs$PP))
        stop("PP contains NA")
    if(any(cs$PP < 0 | cs$PP > 1))
        stop("each PP must be in [0,1]")
    s <- sum(cs$PP)
    if(!(s > 0))
        stop("sum of cs$PP must be positive")
    if(s > 1 + PP_SUM_TOL)
        stop("sum of cs$PP not in [0,1]")
    NULL
}

## Is x a single probability in [0,1]?
## Allows for numerical rounding errors, eg in sums of PPs
is_prob <- function(x) {
    length(x)==1 && !is.na(x) && is.numeric(x) &&
        (x >= 0 || isTRUE(all.equal(x, 0))) && # allows for numerical rounding errors
        (x <= 1 || isTRUE(all.equal(x, 1)))
}
