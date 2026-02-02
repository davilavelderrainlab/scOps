#' Compute profiles from a SCE object and a membership vector or matrix
#'
#' @param sce The SingleCellExperiment object or a matrix.
#' @param group_attr The colData attribute in which to find the membership
#' vector or membership matrix or a membership vector if a matrix is provided
#' @param expM_attr The assays attribute in which to find the expression matrix
#' to use. Defaults to 'logcounts'. If a matrix is passed, it will be ignored.
#' @param na.rm A boolean variable to define if, in the mean, the NA should be
#' considered or not. If TRUE, they are removed before the computation of the
#' mean.
#'
#' @return The SCE with the profile matrix (in which each column is a
#' cluster/group defined in the membership vector/matrix and each row is a gene)
#' saved in rowData under 'P'. The values are the average expression of that
#' gene in that cluster, and if a membership matrix is given with cells having
#' multiple values for each cluster, the weighted average is computed based on
#' the weight in the membership matrix. If a matrix is passed, it returns a matrix. 
#' @export
#'
#' @examples
#' set.seed(123)
#' expM <- matrix(data = sample(seq(0,100,by = 0.1), 15000*1000, replace = TRUE), ncol = 1000)
#' colnames(expM) <- paste0('Cell-', seq(1, 1000))
#' rownames(expM) <- paste0('Gene-', seq(1, 15000))
#' sce <- SingleCellExperiment::SingleCellExperiment(assays = list(logcounts = expM))
#' group <- matrix(data = sample(seq(0,100,by = 0.1), 1000*20, replace = TRUE), ncol = 20)
#' colnames(group) <- paste0('Cluster-', seq(1, 20))
#' rownames(group) <- colnames(sce)
#' sce$MemMat <- group
#' sce <- computeProfiles(sce, 'MemMat')
computeProfiles <- function (sce,
                             group_attr,
                             expM_attr = 'logcounts',
                             na.rm = TRUE) {
    
    #TODO improve the code, by a mile #D4C
    
    # check for SCE or matrix 
    if(!is(sce, 'SingleCellExperiment')){
        M <- sce
        group <- group_attr
        matrix_flag <- TRUE
        #TODO ADD A CHECK FOR MATRIX CLASS 
    } else {
        group <- sce@colData[,group_attr]
        M <- SummarizedExperiment::assays(sce)[[expM_attr]]
        matrix_flag <- FALSE
    }
    
    if(is.factor(group)){
        group <- as.vector(group)
    }
    
    if(is.vector(group)) {
        # define multi-sample groups 
        M_sub <- M[,which(group %in% names(table(group))[which(table(group) > 1)])]
        # define single-sample groups
        M_sub_comp <- as.matrix(M[,which(!group %in% names(table(group))[which(table(group) > 1)])])
        
        # only 1 single-sample group
        if (dim(M_sub_comp)[2] == 1) {
            colnames(M_sub_comp) <- names(table(group))[which(table(group) == 1)]
            
            # multiple single sample groups
        } else {
            colnames(M_sub_comp) <- group[match(colnames(M_sub_comp), colnames(M))]
        }
        
        # extract multi-samples groups 
        group_sub <- group[which(group %in% names(table(group))[which(table(group) > 1)])]
        
        # compute profiles by subgroup based on single- and multi- sample. 
        out_sub <- do.call(cbind, lapply(split(seq_along(group_sub),
                                               #D4C
                                               group_sub), function(cols) {
                                                   if (length(cols) == 1) {
                                                       return(M_sub[, cols])
                                                   } else {
                                                       if (is.vector(M_sub)) {
                                                           return(mean(M_sub[cols],
                                                                       na.rm = na.rm))
                                                       } else {
                                                           return(Matrix::rowMeans(M_sub[,cols],
                                                                                   na.rm = na.rm))
                                                       }
                                                   }
                                               }))
        out <- cbind(M_sub_comp, out_sub)
        # safety default to character
        colnames(out) <- as.character(colnames(out))
        out <- out[, as.character(unique(group))]
    }
    
    # weighted average
    if(is.matrix(group)) {
        if(dim(group)[1] == dim(sce)[1]) {
            group <- t(group)}
        group <- group/apply(group, 1, sum)
        weights_sum <- Matrix::colSums(group)
        out_mat <- base::`%*%`(M, group)
        out <- as.matrix(base::sweep(out_mat, 2, weights_sum, FUN = "/"))
    }
    
    # return for matrix and SCE objects
    if(matrix_flag){
        sce <- out
    } else {
        SummarizedExperiment::rowData(sce)$P <- out
    }
    
    return(sce)
    
}
