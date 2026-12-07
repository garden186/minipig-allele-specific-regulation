# Run once per tissue. Inputs are unique GO-annotated background/foreground gene IDs
# and a two-column data.frame with distinct GO_ID, gene_id pairs (GO biological process).
test_go <- function(background, foreground, annotation) {
    stopifnot(!anyDuplicated(background), !anyDuplicated(foreground),
              all(foreground %in% background), !anyDuplicated(annotation[c("GO_ID","gene_id")]))
    terms <- sort(unique(annotation$GO_ID))
    index <- match(annotation$GO_ID, terms)
    M <- length(background)
    n <- length(foreground)
    stopifnot(n > 0, n <= M)
    K <- tabulate(index[annotation$gene_id %in% background], nbins=length(terms))
    k <- tabulate(index[annotation$gene_id %in% foreground], nbins=length(terms))
    use <- K >= 10 & K <= 500
    r <- data.frame(GO_ID=terms[use], term_background_genes=K[use], term_foreground_genes=k[use])
    r$fold_enrichment <- (k[use]/n)/(K[use]/M)
    r$p <- phyper(r$term_foreground_genes-1,r$term_background_genes,M-r$term_background_genes,n,lower.tail=FALSE)
    r$BH_q <- p.adjust(r$p,"BH")
    r[order(r$BH_q,r$p,r$GO_ID),]
}
