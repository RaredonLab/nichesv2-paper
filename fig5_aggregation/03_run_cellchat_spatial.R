## fig5_aggregation/03_run_cellchat_spatial.R
## Spatial CellChat on every section, with the LRMs NICHESv2 scored (one
## single-gene interaction per LRM, all "Secreted Signaling"), interaction.range =
## 25 um to match the NICHESv2 radius, triMean, nboot = 100, min.cells = 10.
## Counts are normalized per cell (x 1e4, log1p). CellChat needs the scaled
## minimum cell distance in [1, 2]; scale.distance starts at 0.5 and is adjusted
## per section from CellChat's own error message.
## Input : fig5_aggregation/data/expr_for_cellchat.rds; shared/lrm_meta.parquet
## Output: fig5_aggregation/data/cellchat_spatial_communication.parquet
## Usage : Rscript fig5_aggregation/03_run_cellchat_spatial.R [SMOKE]
##         (SMOKE = PNX7_F1_Ad only, nboot 20, nothing written)
## Time  : about 25 minutes

source("config/paths.R")
suppressMessages({library(CellChat); library(Matrix); library(data.table); library(arrow)})
D <- block_dir("fig5_aggregation", "data")
SMOKE <- length(commandArgs(TRUE)) > 0 && commandArgs(TRUE)[1]=="SMOKE"
INTERACTION_RANGE <- 25      # microns, matches NICHESv2 rad25
SCALE_DISTANCE    <- 0.5    # starting value; tuned adaptively per puck
NBOOT <- if (SMOKE) 20L else 100L

X <- readRDS(file.path(D,"expr_for_cellchat.rds")); meta <- X$meta
m <- as.data.table(read_parquet(file.path(SHARED, "lrm_meta.parquet")))
m <- m[ligand %in% rownames(X$counts) & receptor %in% rownames(X$counts)]
iname <- gsub("[|]","_", m$LRM)
interaction <- data.frame(interaction_name=iname, pathway_name=m$ligand, ligand=m$ligand,
  receptor=m$receptor, agonist="",antagonist="",co_A_receptor="",co_I_receptor="",
  evidence=m$evidence, annotation="Secreted Signaling",
  interaction_name_2=paste(m$ligand,m$receptor,sep=" - "), stringsAsFactors=FALSE)
rownames(interaction) <- iname
complex  <- as.data.frame(matrix("",0,5, dimnames=list(NULL,paste0("subunit_",1:5))))
cofactor <- as.data.frame(matrix("",0,16,dimnames=list(NULL,paste0("cofactor",1:16))))
geneInfo <- data.frame(Symbol=rownames(X$counts)); rownames(geneInfo)<-geneInfo$Symbol
DB <- list(interaction=interaction, complex=complex, cofactor=cofactor, geneInfo=geneInfo)

run_puck <- function(pk) {
  sel <- which(meta$TMA==pk); if (length(sel)<200) return(NULL)
  cnt <- X$counts[,sel]; ls <- Matrix::colSums(cnt); ls[ls==0]<-1
  dat <- log1p(Matrix::t(Matrix::t(cnt)/ls)*1e4)
  md <- meta[sel,,drop=FALSE]; coords <- as.matrix(md[,c("x","y")]); rownames(coords)<-rownames(md)
  sf <- data.frame(ratio=1, tol=5)
  cc <- createCellChat(object=dat, meta=md, group.by="Type.6", datatype="spatial",
                       coordinates=coords, spatial.factors=sf)
  cc@DB <- DB; cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc); cc <- identifyOverExpressedInteractions(cc)
  ## adaptive scale.distance: CellChat needs scaled min distance in [1,2] and the
  ## right value differs per puck; parse the suggested bound from its error.
  sd <- SCALE_DISTANCE; cc_prob <- NULL
  for (attempt in 1:6) {
    cc_prob <- tryCatch(
      computeCommunProb(cc, type="triMean", distance.use=TRUE,
        interaction.range=INTERACTION_RANGE, scale.distance=sd,
        contact.dependent=FALSE, nboot=NBOOT),
      error=function(e) { conditionMessage(e) })
    if (!is.character(cc_prob)) break
    num <- as.numeric(sub(".*than\\s*([0-9.]+).*", "\\1", cc_prob))
    if (is.na(num)) stop("scale.distance tuning failed: ", cc_prob)
    sd <- if (grepl("smaller than", cc_prob)) num*0.9 else num*1.1
    message(sprintf("    retry scale.distance=%.3g", sd))
  }
  if (is.character(cc_prob)) stop(cc_prob)
  cc <- cc_prob
  cc <- filterCommunication(cc, min.cells=10)
  df <- subsetCommunication(cc); if (!nrow(df)) return(NULL)
  setDT(df); df[, puck := pk]; df[]
}

pucks <- if (SMOKE) "PNX7_F1_Ad" else sort(unique(meta$TMA))
message(sprintf("running %d puck(s) | interaction.range=%d nboot=%d", length(pucks), INTERACTION_RANGE, NBOOT))
res <- list()
for (pk in pucks) {
  message("=== ", pk, " ===")
  r <- tryCatch(run_puck(pk), error=function(e){message("  ERR ",pk,": ",conditionMessage(e)); NULL})
  if (!is.null(r)) { res[[pk]] <- r; message(sprintf("  %s: %d rows, %d interactions", pk, nrow(r), uniqueN(r$interaction_name))) }
}
out <- rbindlist(res, fill=TRUE)
if (!SMOKE) write_parquet(out, file.path(D,"cellchat_spatial_communication.parquet"))
message(sprintf("done %s: %d rows across %d pucks", if(SMOKE)"(SMOKE)" else "", nrow(out), length(res)))
