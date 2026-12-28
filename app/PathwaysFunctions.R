classify.node.type <- function(node.ids)
{
  node.type <- rep("gene", length(node.ids))
  node.type[grepl("^(chebi:|cpd:|gl:)", node.ids, ignore.case = TRUE)] <- "chemical"
  node.type[startsWith(node.ids, "dr:")] <- "drug"
  is.mirna <- grepl("-mir|-let|mir-|let-", node.ids, ignore.case = TRUE) & node.type == "gene"
  node.type[is.mirna] <- "mirna"
  return(node.type)
}

apply.hide.filters <- function(df, node.col, hide.elements)
{
  if(nrow(df) == 0) return(df)
  if(!"node.type" %in% colnames(df)) {
    df$node.type <- classify.node.type(df[[node.col]])
  }
  hide.types <- c()
  if("Hide chemical entities" %in% hide.elements) hide.types <- c(hide.types, "chemical")
  if("Hide drugs" %in% hide.elements)             hide.types <- c(hide.types, "drug")
  if("Hide miRNAs" %in% hide.elements)            hide.types <- c(hide.types, "mirna")
  if(length(hide.types) == 0) return(df)
  return(df[!df$node.type %in% hide.types, , drop = FALSE])
}

resolve.organism.by.code <- function(id.string)
{
  is.match <- sapply(map.organism$Code, function(code) grepl(code, id.string, fixed = TRUE))
  matches <- map.organism$Code[is.match]
  if(length(matches) == 0) return(NA_character_)
  as.character(map.organism[map.organism$Code == matches[1], "Organism"][1])
}

read.selected.columns <- function(file, wanted, skip = 0)
{
  all.names <- names(data.table::fread(file, nrows = 0, skip = skip))
  clean.names <- sub("^#\\s*", "", all.names)
  idx <- which(clean.names %in% wanted)
  df <- as.data.frame(data.table::fread(file, select = idx, skip = skip))
  colnames(df) <- clean.names[idx]
  df
}

pathway.key <- function(ids)
{
  ids <- as.character(ids)
  ids <- sub("^(R-)[A-Z]{3}-", "\\1", ids)
  ids <- sub("^(path:)[a-z]{2,4}([0-9]+)$", "\\1\\2", ids)
  ids
}

make.pathway.data <- function(id, name, score, pvalue, padj)
{
  df <- data.frame(pathway = as.character(id), name = as.character(name),
                   score = as.numeric(score), pvalue = as.numeric(pvalue), padj = as.numeric(padj),
                   stringsAsFactors = FALSE)
  for(col in c("score","pvalue","padj")) df[[col]][is.nan(df[[col]])] <- NA_real_
  df <- df[!is.na(df$pathway) & !duplicated(df$pathway), , drop = FALSE]
  df$key <- pathway.key(df$pathway)
  rownames(df) <- NULL
  df
}

make.node.data <- function(node, activity, pvalue = NA_real_, padj = NA_real_, direct.target = NA)
{
  n <- length(node)
  df <- data.frame(node = as.character(node), activity = as.numeric(activity),
                   pvalue = rep_len(as.numeric(pvalue), n), padj = rep_len(as.numeric(padj), n),
                   direct.target = rep_len(as.logical(direct.target), n), stringsAsFactors = FALSE)
  for(col in c("pvalue","padj")) df[[col]][is.nan(df[[col]])] <- NA_real_
  df
}

standardize.node.data <- function(d)
{
  if(is.null(d)) return(make.node.data(character(0), numeric(0)))
  for(col in c("pvalue","padj")) if(!col %in% colnames(d)) d[[col]] <- rep(NA_real_, nrow(d))
  if(!"direct.target" %in% colnames(d)) d$direct.target <- rep(NA, nrow(d))
  d
}

read.phensim.file <- function(file)
{
  #Read file header
  con <- file(file,"r")
  file.header <- readLines(con,n=1)
  close(con)
  no.nodes <- make.node.data(character(0), numeric(0))
  pathway.data <- NULL
  pathway.ids <- NULL
  #Read data according to the file format
  if(grepl("Corrected Accumulator",file.header,fixed=T)) {
    type <- "MITHrIL"
    pdata <- read.selected.columns(file, c("Pathway Id","Pathway Name","Corrected Accumulator","pValue","Adjusted pValue"))
    organism <- resolve.organism.by.code(tolower(pdata[1,1]))
    pathway.data <- make.pathway.data(pdata[["Pathway Id"]], pdata[["Pathway Name"]], pdata[["Corrected Accumulator"]],
                                      pdata[["pValue"]], pdata[["Adjusted pValue"]])
    node.data <- no.nodes
  } else if(grepl("Activity Score",file.header,fixed=T)) {
    type <- "PHENSIM"
    pdata <- read.selected.columns(file, c("Pathway Id","Node Id","Activity Score","Pathway Name","Pathway Activity Score",
                                           "Pathway p-value","Pathway Adjusted p-value",
                                           "P-Value","Adjusted P-Value","Is Direct Target"))
    organism <- resolve.organism.by.code(tolower(pdata[1,1]))
    nd <- unique(pdata[,intersect(c("Node Id","Activity Score","P-Value","Adjusted P-Value","Is Direct Target"), colnames(pdata))])
    node.data <- make.node.data(nd[["Node Id"]], nd[["Activity Score"]],
                                if("P-Value" %in% colnames(nd)) nd[["P-Value"]] else NA,
                                if("Adjusted P-Value" %in% colnames(nd)) nd[["Adjusted P-Value"]] else NA,
                                if("Is Direct Target" %in% colnames(nd)) tolower(trimws(as.character(nd[["Is Direct Target"]]))) %in% c("yes","true","1") else NA)
    if(all(c("Pathway Name","Pathway Activity Score") %in% colnames(pdata))) {
      pw <- unique(pdata[,intersect(c("Pathway Id","Pathway Name","Pathway Activity Score","Pathway p-value","Pathway Adjusted p-value"), colnames(pdata))])
      pathway.data <- make.pathway.data(pw[["Pathway Id"]], pw[["Pathway Name"]], pw[["Pathway Activity Score"]],
                                        if("Pathway p-value" %in% colnames(pw)) pw[["Pathway p-value"]] else NA,
                                        if("Pathway Adjusted p-value" %in% colnames(pw)) pw[["Pathway Adjusted p-value"]] else NA)
    }
  } else if(grepl("Perturbation",file.header,fixed=T)) {
    type <- "MITHrIL"
    pdata <- read.selected.columns(file, c("Pathway Id","Gene Id","Perturbation","pValue","Adjusted pValue"))
    organism <- resolve.organism.by.code(tolower(pdata[1,1]))
    pathway.ids <- unique(as.character(pdata[["Pathway Id"]]))
    nd <- unique(pdata[,intersect(c("Gene Id","Perturbation","pValue","Adjusted pValue"), colnames(pdata))])
    node.data <- make.node.data(nd[["Gene Id"]], nd[["Perturbation"]],
                                if("pValue" %in% colnames(nd)) nd[["pValue"]] else NA,
                                if("Adjusted pValue" %in% colnames(nd)) nd[["Adjusted pValue"]] else NA)
  } else {
    type <- "custom"
    node.data <- as.data.frame(fread(file,skip=1))
    node.data <- unique(node.data)
    node.data <- make.node.data(node.data[[1]], node.data[[2]])
    organism.name <- file.header
    organism.row <- map.organism[map.organism$Organism==organism.name,"Organism"]
    organism <- if(length(organism.row)==0) NA_character_ else as.character(organism.row[1])
  }
  final.data <- list(organism=organism,data=node.data,pathway.data=pathway.data,type=type,pathway.ids=pathway.ids)
  return(final.data)
}

cond.has.nodes <- function(cond) !is.null(cond$data) && nrow(cond$data) > 0
cond.has.pathways <- function(cond) !is.null(cond$pathway.data) && nrow(cond$pathway.data) > 0

condition.base.name <- function(file.name, type)
{
  stem <- strsplit(file.name, "\\.")[[1]][1]
  if(identical(type, "MITHrIL")) stem <- sub("[_. -]*(nodes?|pathways?)$", "", stem, ignore.case = TRUE, perl = TRUE)
  stem
}

add.files.to.conditions <- function(data.list, files)
{
  messages <- list()
  note <- function(type, text) messages[[length(messages) + 1]] <<- list(type = type, text = text)
  created <- character(0)
  ids.signature <- function(ids) if(is.null(ids)) NA_character_ else paste0(length(ids), ":", paste(sort(unique(as.character(ids))), collapse = "|"))
  file.ids <- function(d) if(cond.has.pathways(d)) d$pathway.data$pathway else d$pathway.ids
  for(file.index in seq_along(files)) {
    f <- files[[file.index]]
    obj <- f$data
    base <- condition.base.name(f$name, obj$type)
    if(identical(obj$type, "MITHrIL")) {
      obj.has.pathways <- cond.has.pathways(obj)
      obj.ids <- if(obj.has.pathways) obj$pathway.data$pathway else obj$pathway.ids
      candidates <- names(data.list)[vapply(data.list, function(cond) {
        identical(cond$type, "MITHrIL") && identical(as.character(cond$organism), as.character(obj$organism)) &&
          if(obj.has.pathways) (cond.has.nodes(cond) && !cond.has.pathways(cond)) else (cond.has.pathways(cond) && !cond.has.nodes(cond))
      }, logical(1))]
      partner <- NULL
      by.name <- candidates[vapply(candidates, function(n) identical(data.list[[n]]$pair.key, base), logical(1))]
      if(length(by.name) > 0) {
        partner <- by.name[1]
      } else if(length(candidates) > 0) {
        by.content <- candidates[vapply(candidates, function(n) {
          other <- data.list[[n]]
          other.ids <- if(obj.has.pathways) other$pathway.ids else other$pathway.data$pathway
          !is.null(other.ids) && !is.null(obj.ids) && setequal(other.ids, obj.ids)
        }, logical(1))]
        signature <- ids.signature(obj.ids)
        later <- files[seq_along(files) > file.index]
        rivals <- sum(vapply(later, function(g) {
          identical(g$data$type, "MITHrIL") && identical(as.character(g$data$organism), as.character(obj$organism)) &&
            identical(cond.has.pathways(g$data), obj.has.pathways) && identical(ids.signature(file.ids(g$data)), signature)
        }, logical(1)))
        rivals <- rivals + sum(vapply(data.list, function(cond) {
          identical(cond$type, "MITHrIL") && identical(as.character(cond$organism), as.character(obj$organism)) &&
            (if(obj.has.pathways) (cond.has.pathways(cond) && !cond.has.nodes(cond)) else (cond.has.nodes(cond) && !cond.has.pathways(cond))) &&
            identical(ids.signature(file.ids(cond)), signature)
        }, logical(1)))
        if(length(by.content) == 1 && rivals == 0) partner <- by.content
      }
      if(!is.null(partner)) {
        if(obj.has.pathways) {
          data.list[[partner]]$pathway.data <- obj$pathway.data
        } else {
          data.list[[partner]]$data <- obj$data
          data.list[[partner]]$pathway.ids <- obj$pathway.ids
        }
        data.list[[partner]]$files <- c(data.list[[partner]]$files, f$name)
        note("message", paste0("'", f$name, "' added to '", partner, "' (MITHrIL nodes + pathways)."))
        next
      }
    }
    dataname <- base
    existing.names <- names(data.list)
    if(dataname %in% existing.names) {
      suffix <- 2
      candidate <- paste0(dataname,"_",suffix)
      while(candidate %in% existing.names) {
        suffix <- suffix + 1
        candidate <- paste0(dataname,"_",suffix)
      }
      dataname <- candidate
    }
    obj$pair.key <- base
    obj$files <- f$name
    data.list[[dataname]] <- obj
    created <- c(created, dataname)
  }
  for(n in created) {
    cond <- data.list[[n]]
    if(!identical(cond$type, "MITHrIL")) next
    if(!cond.has.nodes(cond)) {
      note("warning", paste0("'", cond$files[1], "' contains only pathway scores: it is available in Pathway comparison. ",
                             "Add the matching MITHrIL nodes file to use it in Node comparison and Network view."))
    } else if(!cond.has.pathways(cond)) {
      note("message", paste0("'", cond$files[1], "' contains only node scores. ",
                             "Add the matching MITHrIL pathways file (same name, _PATHWAYS) to use it in Pathway comparison."))
    }
  }
  list(data.list = data.list, created = created, messages = messages)
}

expand.to.ortho.nodes <- function(genes, data.list, pathway.list, ortho.list)
{
  ref.genes <- if(length(genes)==0) character(0) else sapply(strsplit(genes,"\n"),function(x){x[1]})
  ortho.nodes <- c()
  if(length(ref.genes)==0 || "All" %in% ref.genes) return(list(ref.genes=ref.genes, ortho.nodes=ortho.nodes))
  ref.nets <- unique(sapply(strsplit(genes,"\n"),function(x){x[2]}))
  ref.nets <- ref.nets[ref.nets %in% names(data.list)]
  if(length(ref.nets) > 0) {
    ref.organisms <- unname(sapply(data.list[ref.nets],function(x){x$organism}))
    ref.organisms <- unique(ref.organisms[!is.na(ref.organisms) & ref.organisms %in% names(pathway.list)])
    if(length(ref.organisms) > 0) {
      ref.pathways <- pathway.list[ref.organisms]
      ref.ids <- lapply(ref.pathways,function(x){unique(x[x$nodeName %in% ref.genes,"node"])})
      ortho.nodes <- c(unname(unlist(ref.ids)))
      for(ref.organism in names(ref.ids)) {
        for(net.organism in names(pathway.list)) {
          if(net.organism!=ref.organism) {
            if(ref.organism<=net.organism) {
              ref.ortho <- ortho.list[[paste0(ref.organism,"-",net.organism)]]
            } else {
              ref.ortho <- ortho.list[[paste0(net.organism,"-",ref.organism)]]
            }
            if(!is.null(ref.ortho) && nrow(ref.ortho) > 0) {
              ortho.nodes <- c(ortho.nodes,ref.ortho[ref.ortho[,paste0(ref.organism," id")] %in% ref.ids[[ref.organism]],paste0(net.organism," id")])
            }
          }
        }
      }
    }
  }
  list(ref.genes=ref.genes, ortho.nodes=unique(ortho.nodes))
}

bfs.multi.source <- function(g, start.nodes, mode = "out", max.depth = Inf, blocked = NULL)
{
  if(is.finite(max.depth)) max.depth <- floor(max.depth)
  node.names <- igraph::V(g)$name
  dist <- setNames(rep(NA_integer_, length(node.names)), node.names)
  blocked.id <- if(is.null(blocked)) NA_integer_ else match(blocked, node.names)
  start.ids <- unique(match(start.nodes, node.names))
  start.ids <- setdiff(start.ids[!is.na(start.ids)], blocked.id)
  if(length(start.ids) == 0) return(dist)
  dist[start.ids] <- 0L
  frontier <- start.ids
  d <- 0L
  while(length(frontier) > 0 && d < max.depth) {
    neighbor.ids <- unique(as.integer(unlist(igraph::adjacent_vertices(g, frontier, mode = mode))))
    neighbor.ids <- setdiff(neighbor.ids[is.na(dist[neighbor.ids])], blocked.id)
    if(length(neighbor.ids) == 0) break
    d <- d + 1L
    dist[neighbor.ids] <- d
    frontier <- neighbor.ids
  }
  dist
}

outward.path.edges <- function(src, dst, start.nodes, max.hops)
{
  none <- rep(FALSE, length(src))
  if(length(src) == 0) return(none)
  all.nodes <- unique(c(src, dst))
  make.graph <- function(from, to) {
    igraph::graph_from_data_frame(unique(data.frame(from = from, to = to, stringsAsFactors = FALSE)),
                                  directed = TRUE,
                                  vertices = data.frame(name = all.nodes, stringsAsFactors = FALSE))
  }
  g <- make.graph(src, dst)
  d <- bfs.multi.source(g, start.nodes, "out", max.hops)
  ds <- d[src]
  dd <- d[dst]
  candidate <- !is.na(ds) & !is.na(dd) & ds <= max.hops - 1L & src != dst
  valid <- candidate & dd >= ds
  
  back <- candidate & dd < ds
  if(any(back)) {
    back.rows <- split(which(back), dst[back])
    for(v in names(back.rows)) {
      dv <- bfs.multi.source(g, setdiff(start.nodes, v), "out", max.hops - 1L, blocked = v)
      rows <- back.rows[[v]]
      valid[rows] <- !is.na(dv[src[rows]])
    }
  }
  valid
}

get.paths.through.edges <- function(edges.df, ref.nodes, max.hops = 1, forward = TRUE, backward = TRUE, perturbed.nodes = NULL)
{
  ref.nodes <- unique(ref.nodes)
  roles.df <- data.frame(node = as.character(ref.nodes), path.role = rep("ego", length(ref.nodes)), stringsAsFactors = FALSE)
  empty.result <- list(edges = edges.df[0,], roles = roles.df)
  if(nrow(edges.df) == 0 || length(ref.nodes) == 0) return(empty.result)
  if(is.null(max.hops) || is.na(max.hops) || max.hops < 1) max.hops <- 1
  max.hops <- as.integer(floor(max.hops))
  eligible <- rep(TRUE, nrow(edges.df))
  if(!is.null(perturbed.nodes)) {
    allowed.nodes <- union(perturbed.nodes, ref.nodes)
    eligible <- edges.df$source %in% allowed.nodes & edges.df$target %in% allowed.nodes
  }
  keep <- rep(FALSE, nrow(edges.df))
  if(any(eligible)) {
    sub.edges <- edges.df[eligible, , drop = FALSE]
    keep.sub <- rep(FALSE, nrow(sub.edges))
    if(isTRUE(forward))  keep.sub <- keep.sub | outward.path.edges(sub.edges$source, sub.edges$target, ref.nodes, max.hops)
    if(isTRUE(backward)) keep.sub <- keep.sub | outward.path.edges(sub.edges$target, sub.edges$source, ref.nodes, max.hops)
    keep[eligible] <- keep.sub
  }
  list(edges = edges.df[keep, , drop = FALSE], roles = roles.df)
}

get.ego.network.edges <- function(edges.df, ref.nodes, max.hops = 1)
{
  empty.result <- list(edges = edges.df[0,], roles = data.frame(node = character(0), path.role = character(0), stringsAsFactors = FALSE))
  if(nrow(edges.df) == 0) return(empty.result)
  all.nodes <- unique(c(edges.df$source, edges.df$target))
  ref.nodes <- intersect(ref.nodes, all.nodes)
  if(length(ref.nodes) == 0) return(empty.result)
  if(is.null(max.hops) || is.na(max.hops) || max.hops < 0) max.hops <- 1
  
  g <- igraph::graph_from_data_frame(unique(edges.df[,c("source","target")]), directed = TRUE,
                                     vertices = data.frame(name = all.nodes, stringsAsFactors = FALSE))
  dist <- bfs.multi.source(g, ref.nodes, "all", max.hops)
  neighborhood.nodes <- names(dist)[!is.na(dist)]
  if(length(neighborhood.nodes) == 0) return(empty.result)
  
  relevant.edges <- edges.df[edges.df$source %in% neighborhood.nodes & edges.df$target %in% neighborhood.nodes, , drop = FALSE]
  roles.df <- data.frame(node = ref.nodes, path.role = "ego", stringsAsFactors = FALSE)
  
  list(edges = relevant.edges, roles = roles.df)
}

build.pathway.net <- function(data.list,metapathway.list,pathway.list,ortho.list,
                              networks,pathways,genes,hide.elements,view.mode="neighbors",
                              max.hops=1,forward=TRUE,backward=TRUE,only.perturbed=FALSE)
{
  multilayer.net <- list()
  
  #Get reference genes for gene-centric visualization
  gene.expansion <- expand.to.ortho.nodes(genes, data.list, pathway.list, ortho.list)
  ref.genes <- gene.expansion$ref.genes
  ortho.nodes <- gene.expansion$ortho.nodes
  id.count <- 1
  
  for(net in networks) {
    net.node.data <- data.list[[net]]
    if(is.null(net.node.data)) next
    pathway.info <- pathway.list[[net.node.data$organism]]
    metapathway.info <- metapathway.list[[net.node.data$organism]]
    
    #Retrieve pathway nodes
    pathway.info <- pathway.info[pathway.info$pathwayName %in% pathways,c("node","nodeName","endpoint","node.type")]
    pathway.info <- aggregate(endpoint ~ node + nodeName + node.type, data = pathway.info, FUN = any)
    layer.node.data <- standardize.node.data(net.node.data$data)[,c("node","activity","direct.target")]
    pathway.nodes.info <- merge(pathway.info,layer.node.data,all.x=T)
    pathway.nodes.info[is.na(pathway.nodes.info$activity),"activity"] <- 0
    if(identical(as.character(net.node.data$type),"PHENSIM")) pathway.nodes.info$direct.target[is.na(pathway.nodes.info$direct.target)] <- FALSE
    all.perturbed.nodes <- pathway.nodes.info[!is.na(pathway.nodes.info$activity) & pathway.nodes.info$activity != 0, "node"]
    
    #Hide extra elements, if needed
    always.allowed <- ortho.nodes
    pathway.nodes.filtered <- apply.hide.filters(pathway.nodes.info,"node",hide.elements)
    pathway.nodes.info <- pathway.nodes.info[pathway.nodes.info$node %in% pathway.nodes.filtered$node | pathway.nodes.info$node %in% always.allowed,]
    pathway.nodes.info$layer <- rep(net, nrow(pathway.nodes.info))
    
    #Retrieve pathway edges
    pathway.edges.info <- metapathway.info[metapathway.info$source %in% pathway.nodes.info$node & metapathway.info$target %in% pathway.nodes.info$node,]
    node.roles <- NULL
    if(!"All" %in% ref.genes) {
      if(view.mode=="paths") {
        perturbed.nodes <- if(isTRUE(only.perturbed)) all.perturbed.nodes else NULL
        path.result <- get.paths.through.edges(pathway.edges.info, ortho.nodes, max.hops = max.hops,
                                               forward = forward, backward = backward,
                                               perturbed.nodes = perturbed.nodes)
        pathway.edges.info <- path.result$edges
        node.roles <- path.result$roles
      } else {
        ego.result <- get.ego.network.edges(pathway.edges.info, ortho.nodes, max.hops = max.hops)
        pathway.edges.info <- ego.result$edges
        node.roles <- ego.result$roles
      }
    }
    if(nrow(pathway.edges.info)>0) {
      pathway.nodes.ids <- unique(c(pathway.edges.info$source,pathway.edges.info$target))
      if(!"All" %in% ref.genes) pathway.nodes.ids <- unique(c(pathway.nodes.ids, ortho.nodes))
      pathway.nodes.info <- unique(pathway.nodes.info[pathway.nodes.info$node %in% pathway.nodes.ids,])
    } else if(!"All" %in% ref.genes) {
      pathway.nodes.info <- pathway.nodes.info[pathway.nodes.info$node %in% ortho.nodes,]
    }
    
    if(!is.null(node.roles) && nrow(node.roles)>0) {
      pathway.nodes.info <- merge(pathway.nodes.info, node.roles, by="node", all.x=TRUE)
    } else {
      pathway.nodes.info$path.role <- rep(NA_character_, nrow(pathway.nodes.info))
    }
    
    #Re-map ids
    if(nrow(pathway.nodes.info)>0) {
      pathway.nodes.info$id <- id.count:(id.count+nrow(pathway.nodes.info)-1)
    } else {
      pathway.nodes.info$id <- numeric(0)
    }
    sub.nodes.info <- pathway.nodes.info[,c("node","id")]
    pathway.edges.info <- merge(pathway.edges.info,sub.nodes.info,by.x="source",by.y="node")
    colnames(pathway.edges.info)[colnames(pathway.edges.info)=="id"] <- "sourceId"
    pathway.edges.info <- merge(pathway.edges.info,sub.nodes.info,by.x="target",by.y="node")
    colnames(pathway.edges.info)[colnames(pathway.edges.info)=="id"] <- "targetId"
    pathway.edges.info <- pathway.edges.info[,c("sourceId","source","sourceName","targetId","target","targetName","weight")]
    id.count <- id.count+nrow(pathway.nodes.info)
    
    #Add node and edge data to the final network
    multilayer.net[[net]] <- list(nodes=pathway.nodes.info,edges=pathway.edges.info)
    
  }
  
  if(length(multilayer.net) == 0) {
    empty.nodes <- data.frame(node=character(),nodeName=character(),endpoint=logical(),
                              node.type=character(),activity=numeric(),direct.target=logical(),layer=character(),
                              id=integer(),stringsAsFactors=FALSE)
    empty.edges <- data.frame(sourceId=integer(),source=character(),sourceName=character(),
                              targetId=integer(),target=character(),targetName=character(),
                              weight=numeric(),type=character(),stringsAsFactors=FALSE)
    return(list(nodes=empty.nodes,edges=empty.edges))
  }
  
  #Merge nodes and edges in a unique multilayer network
  multilayer.nodes <- lapply(multilayer.net,function(el){el$nodes})
  multilayer.nodes <- do.call(rbind,multilayer.nodes)
  multilayer.nodes <- multilayer.nodes[!duplicated(multilayer.nodes$id),]
  multilayer.edges <- lapply(multilayer.net,function(el){el$edges})
  multilayer.edges <- do.call(rbind,multilayer.edges)
  if(nrow(multilayer.edges)>0) {
    multilayer.edges$type <- "intra"
  } else {
    multilayer.edges$type <- character(0)
  }
  
  #Create inter-layer connections
  if(length(multilayer.net)>1) {
    net.pairs <- t(combn(names(multilayer.net),2))
    for(i in 1:nrow(net.pairs)) {
      net1 <- net.pairs[i,1]
      net2 <- net.pairs[i,2]
      org1 <- data.list[[net1]]$organism
      org2 <- data.list[[net2]]$organism
      
      sorted.orgs <- sort(c(org1,org2))
      first.org <- sorted.orgs[1]
      second.org <- sorted.orgs[2]
      net.for.first  <- if(org1==first.org) net1 else net2
      net.for.second <- if(org1==first.org) net2 else net1
      
      ortho.data <- ortho.list[[paste0(first.org,"-",second.org)]]
      if(is.null(ortho.data) || nrow(ortho.data)==0) next
      
      ortho.data <- ortho.data[ortho.data[,paste0(first.org," id")] %in% multilayer.nodes$node &
                                 ortho.data[,paste0(second.org," id")] %in% multilayer.nodes$node,]
      if(nrow(ortho.data)>0) {
        ortho.data <- ortho.data[,c(paste0(first.org," id"),paste0(first.org," symbol"),
                                    paste0(second.org," id"),paste0(second.org," symbol"))]
        colnames(ortho.data) <- c("source","sourceName","target","targetName")
        ortho.data <- merge(ortho.data,multilayer.net[[net.for.first]]$nodes[,c("node","id")],by.x="source",by.y="node")
        colnames(ortho.data)[colnames(ortho.data)=="id"] <- "sourceId"
        ortho.data <- merge(ortho.data,multilayer.net[[net.for.second]]$nodes[,c("node","id")],by.x="target",by.y="node")
        colnames(ortho.data)[colnames(ortho.data)=="id"] <- "targetId"
        ortho.data <- ortho.data[,c("sourceId","source","sourceName","targetId","target","targetName")]
        ortho.data$weight <- 0
        ortho.data$type <- "inter"
        multilayer.edges <- rbind(multilayer.edges,ortho.data)
        multilayer.edges <- multilayer.edges[!duplicated(multilayer.edges[,c("sourceId","targetId")]),]
      }
    }
  }
  
  return(list(nodes=multilayer.nodes,edges=multilayer.edges))
  
}

DIRECT.TARGET.MARK <- "\u2605"

get.legend.info <- function(multilayer.nodes)
{
  net.names <- unique(multilayer.nodes$layer)
  num.layers <- length(net.names)
  col.borders <- c("#0072B2","#D55E00","#009E73")
  has.direct <- "direct.target" %in% colnames(multilayer.nodes) && any(multilayer.nodes$direct.target %in% TRUE)
  list(net.names = net.names, colors = col.borders[seq_len(num.layers)], has.direct.target = has.direct)
}

resolve.layer.overlaps <- function(x, y.pref, priority = seq_along(x), band.lo = -Inf, band.hi = Inf,
                                   dx.min = 0.13, dy.min = 0.17)
{
  n <- length(x)
  y <- rep(NA_real_, n)
  if(n == 0) return(y)
  offsets <- c(0, as.vector(rbind(seq_len(40), -seq_len(40)))) * dy.min
  fine <- if(is.finite(band.lo) && is.finite(band.hi)) seq(band.lo, band.hi, by = dy.min / 4) else numeric(0)
  placed <- integer(0)
  for(i in priority) {
    chosen <- y.pref[i]
    near <- placed[abs(x[placed] - x[i]) < dx.min]
    if(length(near) > 0 && any(abs(y[near] - chosen) < dy.min - 1e-9)) {
      cand <- unique(c(y.pref[i] + offsets, fine))
      cand <- cand[cand >= band.lo - 1e-9 & cand <= band.hi + 1e-9]
      if(length(cand) == 0) cand <- y.pref[i]
      conflicts <- vapply(cand, function(cy) sum(abs(y[near] - cy) < dy.min - 1e-9), numeric(1))
      best <- which(conflicts == min(conflicts))
      chosen <- cand[best[which.min(abs(cand[best] - y.pref[i]))]]
    }
    y[i] <- chosen
    placed <- c(placed, i)
  }
  y
}

layer.band.height <- function(n.max) max(1, 0.022 * n.max)

plot.pathway <- function(multilayer.nodes,multilayer.edges,background="white",view.mode="neighbors")
{
  if(nrow(multilayer.nodes)==0) {
    return(visNetwork(data.frame(id=integer(),label=character()),
                      data.frame(from=integer(),to=integer()),
                      background = background) %>%
             visPhysics(enabled = F))
  }
  
  if(nrow(multilayer.nodes)>0)
  {
    layer.order <- unique(multilayer.nodes$layer)
    multilayer.nodes$level <- match(multilayer.nodes$layer, layer.order)
    
    #Set node labels
    colnames(multilayer.nodes)[2] <- "label"
    
    #Set node colors
    if(all(multilayer.nodes$activity==0)) {
      multilayer.nodes$color.background <- "grey"
    } else {
      max.val <- ceiling(max(abs(min(multilayer.nodes$activity)),
                             abs(max(multilayer.nodes$activity))))
      min.val <- -max.val
      activity.scores.normalized <- (multilayer.nodes$activity-min.val)/(max.val-min.val)
      activity.colors <- colorRamp(c("blue","grey","red"))(activity.scores.normalized)
      activity.colors <- apply(activity.colors, 1, function(x) rgb(x[1]/255,x[2]/255,x[3]/255) )
      multilayer.nodes$color.background <- activity.colors
    }
    
    #Set border color for orthologous nodes.
    border.colors <- rep("#0072B2",nrow(multilayer.nodes))
    border.colors[multilayer.nodes$level==2] <- "#D55E00"
    border.colors[multilayer.nodes$level==3] <- "#009E73"
    multilayer.nodes$color.border <- border.colors
    
    #Set node border width
    multilayer.nodes$borderWidth <- 3
    
    #Set a square shape for endpoint nodes
    nodes.shape <- rep("dot",nrow(multilayer.nodes))
    nodes.shape[multilayer.nodes$endpoint==T] <- "square"
    multilayer.nodes$shape <- nodes.shape
    
    #Node size
    multilayer.nodes$size <- 25
    
    #Set tooltip string for nodes
    multilayer.nodes$title <- paste0("Score: ",round(multilayer.nodes$activity,3))
    
    #Target diretti (solo file PHENSIM, colonna "Is Direct Target"): stella davanti al nome e riga
    #nel tooltip. Per i layer non PHENSIM il valore e' NA e non si mostra nulla.
    if(!"direct.target" %in% colnames(multilayer.nodes)) multilayer.nodes$direct.target <- NA
    is.direct <- !is.na(multilayer.nodes$direct.target) & multilayer.nodes$direct.target
    known.target <- !is.na(multilayer.nodes$direct.target)
    multilayer.nodes$title[known.target] <- paste0(multilayer.nodes$title[known.target],
                                                   "<br>Direct target: ", ifelse(is.direct[known.target], "Yes", "No"))
    multilayer.nodes$label[is.direct] <- paste0(DIRECT.TARGET.MARK, " ", multilayer.nodes$label[is.direct])
    
    #Highlight selected nodes
    if("path.role" %in% colnames(multilayer.nodes)) {
      is.ego <- !is.na(multilayer.nodes$path.role) & multilayer.nodes$path.role == "ego"
      multilayer.nodes$color.border[is.ego] <- "#8E44AD"
      multilayer.nodes$borderWidth[is.ego] <- 6
      multilayer.nodes$title <- ifelse(is.ego, paste0(multilayer.nodes$title,"<br>Reference node"),
                                       multilayer.nodes$title)
    }
  }
  
  if(nrow(multilayer.edges)>0)
  {
    #Set arrow type for inhibition and activation edges
    arrow.type <- rep("arrow",nrow(multilayer.edges))
    arrow.type[multilayer.edges$weight<0] <- "bar"
    arrow.type[multilayer.edges$type=="intra" & multilayer.edges$weight==0] <- NA
    arrow.type[multilayer.edges$type=="inter"] <- NA
    multilayer.edges$arrows.to.type <- arrow.type
    
    #Set edge style for intra- and inter-layer edges
    multilayer.edges$dashes <- F
    multilayer.edges[multilayer.edges$type=="inter","dashes"] <- T
  }
  
  #Set legend for nodes and edges
  net.names <- unique(multilayer.nodes$layer)
  num.layers <- length(net.names)
  col.borders <- c("#0072B2","#D55E00","#009E73")
  
  #Set edge weights for plotting network
  edge.plot.weigths <- rep(1,nrow(multilayer.edges))
  edge.plot.weigths[multilayer.edges$weight==0] <- 2
  
  #Plot pathway
  colnames(multilayer.edges)[1] <- "from"
  colnames(multilayer.edges)[4] <- "to"
  multilayer.plot <- visNetwork(multilayer.nodes, multilayer.edges, background = background) %>%
    visPhysics(enabled = F) %>%
    visEdges(arrows="to",color = "black") %>%
    visOptions(clickToUse = F) %>%
    visInteraction(hover = TRUE) %>%
    visNodes(font=list(color="black", size=20))
  if(num.layers==1) {
    multilayer.plot <- visIgraphLayout(multilayer.plot,layout="layout_with_kk", type = "full", weights=edge.plot.weigths)
  } else {
    multilayer.plot <- visIgraphLayout(multilayer.plot,layout="layout_with_sugiyama", layers = multilayer.nodes$level, type="full")
    window <- layer.band.height(max(table(multilayer.nodes$level)))
    span <- 0.25
    net.space <- window+span
    lower.limit <- -(net.space*num.layers/2)
    
    layout.nodes <- multilayer.plot$x$nodes
    band.lo <- function(i) lower.limit + (i-1)*net.space
    
    idx1 <- which(layout.nodes$level==1)
    y1 <- runif(length(idx1), band.lo(1), band.lo(1)+window)
    layout.nodes$y[idx1] <- resolve.layer.overlaps(layout.nodes$x[idx1], y1, order(layout.nodes$x[idx1]),
                                                   band.lo(1), band.lo(1)+window)
    
    inter.edges <- multilayer.edges[multilayer.edges$type=="inter", c("from","to")]
    for(i in 2:num.layers) {
      ids.prev <- layout.nodes$id[layout.nodes$level==(i-1)]
      ids.cur  <- layout.nodes$id[layout.nodes$level==i]
      prev.to.cur <- inter.edges[inter.edges$from %in% ids.prev & inter.edges$to %in% ids.cur, ]
      cur.to.prev <- inter.edges[inter.edges$from %in% ids.cur & inter.edges$to %in% ids.prev, ]
      pairs <- rbind(data.frame(prev=prev.to.cur$from, cur=prev.to.cur$to),
                     data.frame(prev=cur.to.prev$to,   cur=cur.to.prev$from))
      pairs <- pairs[!duplicated(pairs$cur),]
      idx.cur <- which(layout.nodes$level==i)
      x.cur <- layout.nodes$x[idx.cur]
      partner.ids <- pairs$prev[match(layout.nodes$id[idx.cur], pairs$cur)]
      has.partner <- !is.na(partner.ids)
      
      y.pref <- rep(NA_real_, length(idx.cur))
      y.pref[has.partner] <- net.space + layout.nodes$y[match(partner.ids[has.partner], layout.nodes$id)]
      free <- which(!has.partner)
      if(length(free) > 0) {
        rank.free <- rank(x.cur[free], ties.method = "first") - 1
        n.rows <- max(4, floor(window / 0.2))
        y.pref[free] <- band.lo(i) + 0.1 + (rank.free %% n.rows) * (window - 0.2) / (n.rows - 1)
      }
      priority <- c(which(has.partner)[order(x.cur[has.partner])], free[order(x.cur[free])])
      layout.nodes$y[idx.cur] <- resolve.layer.overlaps(x.cur, y.pref, priority, band.lo(i), band.lo(i)+window)
    }
    multilayer.plot$x$nodes <- layout.nodes
  }
  
  return(multilayer.plot)
  
}

truncate.label <- function(x, max.chars = 40)
{
  ifelse(nchar(x) > max.chars, paste0(substr(x, 1, max.chars - 1), "\u2026"), x)
}

get.list.selectable.nodes <- function(list.pathways,list.networks,data.list,pathway.list)
{
  list.options <- list()
  for(network in list.networks) {
    organism <- data.list[[network]]$organism
    pathway.nodes <- pathway.list[[organism]]
    list.nodes <- unique(pathway.nodes[pathway.nodes$pathwayName %in% list.pathways,c("node","nodeName","node.type")])
    list.nodes <- list.nodes[order(list.nodes$nodeName),]
    final.options <- paste0(list.nodes$nodeName,"\n",network,"\n",list.nodes$node.type)
    names(final.options) <- truncate.label(list.nodes$nodeName)
    list.options[[network]] <- final.options
  }
  return(list.options)
}

get.list.selectable.pathways <- function(list.nodes,data.list,pathway.list)
{
  #Group nodes by network
  nodes.info <- do.call(rbind,strsplit(list.nodes, "\n"))
  nodes.info <- split(nodes.info[,1],nodes.info[,2])
  
  #For each organism, get list of selectable pathways
  list.options <- unique(unlist(sapply(names(nodes.info),function(network){
    nodes.list <- nodes.info[[network]]
    organism <- data.list[[network]]$organism
    pathway.info <- pathway.list[[organism]]
    sel.pathways <- unique(pathway.info[pathway.info$nodeName %in% nodes.list,"pathwayName"])
    return(sel.pathways)
  })))
  
  names(list.options) <- truncate.label(list.options)
  return(list.options)
}

filter.selectable.nodes <- function(starting.list.nodes,list.networks)
{
  starting.list.nodes[list.networks]
}

fast.unique <- function(df) as.data.frame(unique(data.table::as.data.table(df)))

get.ortholog.pairs <- function(ortho.list, org1, org2)
{
  no.pairs <- data.frame(id1 = character(0), id2 = character(0), stringsAsFactors = FALSE)
  if(identical(org1, org2)) return(no.pairs)
  col1 <- paste0(org1, " id")
  col2 <- paste0(org2, " id")
  for(pair.name in c(paste0(org1, "-", org2), paste0(org2, "-", org1))) {
    ortho <- ortho.list[[pair.name]]
    if(!is.null(ortho) && nrow(ortho) > 0 && all(c(col1, col2) %in% colnames(ortho))) {
      pairs <- data.frame(id1 = as.character(ortho[[col1]]), id2 = as.character(ortho[[col2]]), stringsAsFactors = FALSE)
      return(unique(pairs[!is.na(pairs$id1) & !is.na(pairs$id2), , drop = FALSE]))
    }
  }
  no.pairs
}

build.node.comparison.table <- function(data.list, pathway.list, ortho.list = list(), pathways = NULL)
{
  empty.table <- function() {
    tbl <- data.frame(delta = numeric(0), pathwaysList = character(0), stringsAsFactors = FALSE)
    attr(tbl, "name.cols") <- character(0)
    attr(tbl, "score.cols") <- character(0)
    tbl
  }
  if(length(data.list) == 0) return(empty.table())
  
  layer.org <- vapply(data.list, function(d) as.character(d$organism)[1], character(1))
  has.nodes <- vapply(data.list, cond.has.nodes, logical(1))
  valid.layers <- names(data.list)[!is.na(layer.org) & layer.org %in% names(pathway.list) & has.nodes]
  if(length(valid.layers) == 0) return(empty.table())
  organisms <- unique(layer.org[valid.layers])
  
  vertices <- do.call(rbind, lapply(organisms, function(org) {
    u <- fast.unique(pathway.list[[org]][, c("node","nodeName")])
    u <- u[order(u$node), ]
    u <- u[!duplicated(u$node), ]
    u <- u[!duplicated(u$nodeName), ]
    data.frame(org = org, node = as.character(u$node), nodeName = as.character(u$nodeName), stringsAsFactors = FALSE)
  }))
  vertices$key <- paste(vertices$org, vertices$node, sep = "\t")
  n.vertices <- nrow(vertices)
  
  cliques <- list()
  if(length(organisms) > 1) {
    edge.list <- lapply(utils::combn(organisms, 2, simplify = FALSE), function(pr) {
      pairs <- get.ortholog.pairs(ortho.list, pr[1], pr[2])
      from <- match(paste(pr[1], pairs$id1, sep = "\t"), vertices$key)
      to <- match(paste(pr[2], pairs$id2, sep = "\t"), vertices$key)
      known <- !is.na(from) & !is.na(to)
      if(!any(known)) NULL else cbind(from[known], to[known])
    })
    edges <- do.call(rbind, Filter(Negate(is.null), edge.list))
    if(!is.null(edges) && nrow(edges) > 0) {
      g <- igraph::simplify(igraph::make_graph(as.vector(t(edges)), n = n.vertices, directed = FALSE))
      cliques <- lapply(igraph::max_cliques(g, min = 2), as.integer)
    }
  }
  row.members <- c(cliques, as.list(setdiff(seq_len(n.vertices), unlist(cliques))))
  n.rows <- length(row.members)
  members <- data.frame(row = rep(seq_len(n.rows), lengths(row.members)), vertex = unlist(row.members))
  members$org <- vertices$org[members$vertex]
  
  field.matrix <- function(field) {
    m <- vapply(valid.layers, function(net) {
      org <- layer.org[[net]]
      d <- standardize.node.data(data.list[[net]]$data)
      org.vertices <- which(vertices$org == org)
      mt <- match(as.character(d$node), vertices$node[org.vertices])
      use <- !is.na(mt) & !duplicated(d$node)
      value <- rep(NA_real_, n.vertices)
      value[org.vertices[mt[use]]] <- as.numeric(d[[field]][use])
      mo <- members[members$org == org, ]
      value[mo$vertex][match(seq_len(n.rows), mo$row)]
    }, numeric(n.rows))
    matrix(m, nrow = n.rows, dimnames = list(NULL, valid.layers))
  }
  score.mat <- field.matrix("activity")
  pval.mat <- field.matrix("pvalue")
  padj.mat <- field.matrix("padj")
  present <- which(rowSums(!is.na(score.mat)) > 0)
  
  membership <- do.call(rbind, lapply(organisms, function(org) {
    pw <- fast.unique(pathway.list[[org]][, c("nodeName","pathwayName")])
    org.vertices <- which(vertices$org == org)
    data.frame(vertex = org.vertices[match(as.character(pw$nodeName), vertices$nodeName[org.vertices])],
               pathwayName = as.character(pw$pathwayName), stringsAsFactors = FALSE)
  }))
  membership <- fast.unique(membership[!is.na(membership$vertex), ])
  if(!is.null(pathways) && length(pathways) > 0) {
    selected.vertices <- unique(membership$vertex[membership$pathwayName %in% pathways])
    present <- intersect(present, unique(members$row[members$vertex %in% selected.vertices]))
  }
  if(length(present) == 0) return(empty.table())
  
  tbl <- data.frame(row.names = seq_along(present))
  name.cols <- paste0("nodeName.", organisms)
  for(i in seq_along(organisms)) {
    mo <- members[members$org == organisms[i], ]
    tbl[[name.cols[i]]] <- vertices$nodeName[mo$vertex][match(present, mo$row)]
  }
  for(net in valid.layers) tbl[[net]] <- score.mat[present, net]
  
  mat <- score.mat[present, , drop = FALSE]
  mat[is.na(mat)] <- 0
  tbl$delta <- apply(mat, 1, max) - apply(mat, 1, min)
  
  row.pathways <- merge(data.table::as.data.table(members[members$row %in% present, c("row","vertex")]),
                        data.table::as.data.table(membership), by = "vertex", allow.cartesian = TRUE)
  row.pathways <- fast.unique(as.data.frame(row.pathways)[, c("row","pathwayName")])
  row.pathways <- row.pathways[order(row.pathways$row, row.pathways$pathwayName), ]
  pathway.text <- vapply(split(row.pathways$pathwayName, row.pathways$row), paste, character(1), collapse = "|||")
  tbl$pathwaysList <- unname(pathway.text[as.character(present)])
  tbl$pathwaysList[is.na(tbl$pathwaysList)] <- ""
  pval.cols <- paste0("pval.", valid.layers)
  padj.cols <- paste0("padj.", valid.layers)
  for(i in seq_along(valid.layers)) {
    tbl[[pval.cols[i]]] <- pval.mat[present, valid.layers[i]]
    tbl[[padj.cols[i]]] <- padj.mat[present, valid.layers[i]]
  }
  
  sort.name <- tbl[[name.cols[1]]]
  for(col in name.cols[-1]) sort.name <- ifelse(is.na(sort.name), tbl[[col]], sort.name)
  tbl <- tbl[order(-tbl$delta, sort.name), , drop = FALSE]
  rownames(tbl) <- NULL
  
  attr(tbl, "name.cols") <- name.cols
  attr(tbl, "score.cols") <- valid.layers
  attr(tbl, "pval.cols") <- pval.cols
  attr(tbl, "padj.cols") <- padj.cols
  attr(tbl, "score.type") <- vapply(valid.layers, function(l) {
    t <- data.list[[l]]$type
    if(is.null(t)) "custom" else as.character(t)
  }, character(1))
  tbl
}

filter.node.comparison.table <- function(tbl, pathways)
{
  if(is.null(pathways) || length(pathways) == 0) return(tbl)
  keep <- vapply(strsplit(tbl$pathwaysList, "|||", fixed = TRUE), function(x) any(x %in% pathways), logical(1))
  filtered <- tbl[keep, , drop = FALSE]
  rownames(filtered) <- NULL
  for(a in c("name.cols","score.cols","pval.cols","padj.cols","score.type")) attr(filtered, a) <- attr(tbl, a)
  filtered
}

node.comparison.columns <- function(tbl)
{
  score.cols <- attr(tbl, "score.cols")
  name.cols <- attr(tbl, "name.cols")
  if(is.null(score.cols)) {
    name.cols <- grep("^nodeName", colnames(tbl), value = TRUE)
    score.cols <- setdiff(colnames(tbl), c(name.cols, "delta", "pathwaysList"))
    score.cols <- score.cols[!grepl("^(pval|padj)\\.", score.cols)]
  }
  list(name.cols = name.cols, score.cols = score.cols)
}

compute.abs.max <- function(node.comparison.table)
{
  score.cols <- node.comparison.columns(node.comparison.table)$score.cols
  if(length(score.cols) == 0) return(1)
  all.vals <- unlist(node.comparison.table[,score.cols,drop=FALSE])
  all.vals <- all.vals[!is.na(all.vals)]
  if(length(all.vals) == 0 || all(all.vals == 0)) return(1)
  ceiling(max(abs(min(all.vals)), abs(max(all.vals))))
}

get.pathway.keys.for.nodes <- function(node.names, data.list, pathway.list, ortho.list = list())
{
  has.pathways <- vapply(data.list, cond.has.pathways, logical(1))
  organisms <- unique(as.character(vapply(data.list[has.pathways], function(d) as.character(d$organism)[1], character(1))))
  organisms <- organisms[!is.na(organisms) & organisms %in% names(pathway.list)]
  if(length(organisms) == 0 || length(node.names) == 0) return(character(0))
  
  start.ids <- lapply(setNames(organisms, organisms), function(org) {
    pl <- pathway.list[[org]]
    unique(as.character(pl$node[pl$nodeName %in% node.names]))
  })
  ids <- start.ids
  if(length(organisms) > 1) {
    for(pr in utils::combn(organisms, 2, simplify = FALSE)) {
      pairs <- get.ortholog.pairs(ortho.list, pr[1], pr[2])
      if(nrow(pairs) == 0) next
      ids[[pr[2]]] <- union(ids[[pr[2]]], pairs$id2[pairs$id1 %in% start.ids[[pr[1]]]])
      ids[[pr[1]]] <- union(ids[[pr[1]]], pairs$id1[pairs$id2 %in% start.ids[[pr[2]]]])
    }
  }
  keys <- lapply(organisms, function(org) {
    pl <- pathway.list[[org]]
    pathway.key(pl$pathway[as.character(pl$node) %in% ids[[org]]])
  })
  unique(unlist(keys))
}

get.pathway.filter.node.names <- function(data.list, pathway.list)
{
  has.pathways <- vapply(data.list, cond.has.pathways, logical(1))
  organisms <- unique(as.character(vapply(data.list[has.pathways], function(d) as.character(d$organism)[1], character(1))))
  organisms <- organisms[!is.na(organisms) & organisms %in% names(pathway.list)]
  if(length(organisms) == 0) return(character(0))
  sort(unique(unlist(lapply(organisms, function(org) as.character(pathway.list[[org]]$nodeName)))))
}

build.pathway.comparison.table <- function(data.list, pathway.list = list(), ortho.list = list(), nodes = NULL)
{
  empty.table <- function() {
    tbl <- data.frame(pathway = character(0), delta = numeric(0), pathwayKey = character(0), stringsAsFactors = FALSE)
    attr(tbl, "score.cols") <- character(0)
    attr(tbl, "padj.cols") <- character(0)
    attr(tbl, "score.type") <- character(0)
    tbl
  }
  layers <- names(data.list)[vapply(data.list, cond.has.pathways, logical(1))]
  if(length(layers) == 0) return(empty.table())
  
  keys <- unique(unlist(lapply(layers, function(l) data.list[[l]]$pathway.data$key)))
  keys <- keys[!is.na(keys)]
  if(!is.null(nodes) && length(nodes) > 0) {
    keys <- keys[keys %in% get.pathway.keys.for.nodes(nodes, data.list, pathway.list, ortho.list)]
  }
  if(length(keys) == 0) return(empty.table())
  
  names.by.key <- rep(NA_character_, length(keys))
  score.mat <- matrix(NA_real_, nrow = length(keys), ncol = length(layers), dimnames = list(NULL, layers))
  padj.mat <- score.mat
  pval.mat <- score.mat
  for(l in layers) {
    pd <- data.list[[l]]$pathway.data
    m <- match(keys, pd$key)
    score.mat[, l] <- pd$score[m]
    padj.mat[, l] <- pd$padj[m]
    pval.mat[, l] <- pd$pvalue[m]
    names.by.key <- ifelse(is.na(names.by.key), pd$name[m], names.by.key)
  }
  
  tbl <- data.frame(pathway = names.by.key, stringsAsFactors = FALSE)
  for(l in layers) tbl[[l]] <- score.mat[, l]
  zero.filled <- score.mat
  zero.filled[is.na(zero.filled)] <- 0
  tbl$delta <- apply(zero.filled, 1, max) - apply(zero.filled, 1, min)
  padj.cols <- paste0("padj.", layers)
  pval.cols <- paste0("pval.", layers)
  for(i in seq_along(layers)) {
    tbl[[pval.cols[i]]] <- pval.mat[, layers[i]]
    tbl[[padj.cols[i]]] <- padj.mat[, layers[i]]
  }
  tbl$pathwayKey <- keys
  
  max.abs <- apply(abs(zero.filled), 1, max)
  tbl <- tbl[order(-tbl$delta, -max.abs, tbl$pathway), , drop = FALSE]
  rownames(tbl) <- NULL
  
  attr(tbl, "score.cols") <- layers
  attr(tbl, "pval.cols") <- pval.cols
  attr(tbl, "padj.cols") <- padj.cols
  attr(tbl, "score.type") <- vapply(layers, function(l) {
    t <- data.list[[l]]$type
    if(is.null(t)) "custom" else as.character(t)
  }, character(1))
  tbl
}

filter.pathway.comparison.table <- function(tbl, keys)
{
  if(is.null(keys)) return(tbl)
  filtered <- tbl[tbl$pathwayKey %in% keys, , drop = FALSE]
  rownames(filtered) <- NULL
  for(a in c("score.cols","pval.cols","padj.cols","score.type")) attr(filtered, a) <- attr(tbl, a)
  filtered
}

compute.pathway.abs.max <- function(tbl)
{
  score.cols <- attr(tbl, "score.cols")
  types <- attr(tbl, "score.type")
  if(length(score.cols) == 0) return(numeric(0))
  max.by.type <- vapply(unique(types), function(tp) {
    vals <- unlist(tbl[, score.cols[types == tp], drop = FALSE])
    vals <- vals[!is.na(vals)]
    if(length(vals) == 0 || all(vals == 0)) 1 else ceiling(max(abs(vals)))
  }, numeric(1))
  setNames(unname(max.by.type[types]), score.cols)
}

metapathway.list <- list()
pathway.list <- list()
ortho.list <- list()
map.organism <- read.table("Data/mapOrganism.txt",header=T,sep="\t")
