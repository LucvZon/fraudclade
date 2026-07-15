library(shiny)
library(bslib)
library(ape)

# ==========================================
# 1. MOCK REFERENCE DATA (Embedded for speed)
# ==========================================
REFERENCE_FASTA <- ">Ref_Clade_A
gactccgcaagaagaagcaaaaaattaaagaagtgagtttaa-aatggaagggtggtatctggttgctcttggagtctactatacgctgacactggcaatgcctaaaaccatttatgagcttaaaatggaatgcccgcatactgtgggtctcggtcaaggttacattattggctcaacagaattgggtttgatctcaattgaggctgcatctgatataaagcttgagagctcttgtaattttgatcttcatacaacgtctatggcccagaagagtttcacccaagttgaatggaggaagaaaagtgacacaactgataccacaaatgctgcatccaccacctttgaagcacagaccaaaactgttaaccttagagggacctgtatattggcacctgaactttatgatacattaaagaaagtaaaaaagacagttctatgctatgatctcacatgcaatcagacacattgtcagccaactgtttatctgattgcacctgtactgacatgcatgtcaattagaagttgtatggctagtgtgtttacaagtaggattcaagtgatctatgaaaagacacattgtgtaacaggtcagctgattgagggtcagtgtttcaatccagcacacacattgacattatctcaacctgctcacacttacgatactgtcaccctacctatctcttgtttttttacaccaaagaagtcggagcagctaaaagttataaaaacatttgaagggattctgacaaagacagggtgcacggagaatgcattgcaaggttattatgtgtgttttttagggagtcattcagaacctttaatcgttccaagtctggaggacatacggtctgctgaagttgtcagtaggatgcttgtacaccctagaggagaggaccatgatgccatacaaaattcacagagttacttgagaatagtgggacctatcacagcaaaagtaccatcaactagttccacagataccctaaaggggacagcctttgcaggcgtcccaatgtatagctccttatctacactagtcagaaatgcggacccagaatttgtgttttctccaggtataatacctgaatctaatcacagtgtatgtgataagaagacagtacctatcacatggacaggctacttaccaatatcaggggagatggaaaaagtgactggatgtacagttttctgtacactggcgggacctggtgctagctgtgaggcctattctgaaaatggtatctttaacatcagttccccaacatgtcttgtcaacaaagtccaaagatttagaggatctgaacagaagataaattttatctgtcagcgggtagatcaggatgtcattgtatactgtaatgggcagaagaaagtcatattaaccaaaactttggttattgggcagtgtatttatacattcacaagcctattttcattgatgcctgatgtagcccactcactcgctgtagaattatgtgtcccgggattacacgggtgggccactgtcatgctactatcaacattctgcttcgggtgggtcctgattcctgcagtaacgttaataatattaaaatgtctaagggttttgacattttcttgttcccattacactaatgaatcaaaatttaaattcatcctggaaaaagttaaagttgaataccagaagactatgggatcaatggtgtgtgatgtatgtcatcacgagtgtgaaactgcaaaggaacttgaatcacatagacaaagttgcattaatggacaatgtccttattgcatgacaataactgaagcaactgaaagtgccttacaagcccattattccatttgtaaattgacaggaagatttcaggaggcattaaaaaagtcactgaagaagccggaggtaaaaaaaggttgttacagaacacttggggtattccgatacaaaagtagatgttatgtgggtttggtatggtgcctattgctgacatgtgaaattgttatttgggccgcaagtgcagagactccactaatggaatcaggttggtcagatacagctcatggtgtcggcgagattccaatgaagacagacttagagctagacttttcactgccttcttcatcctcttatagttacaggagaaagcttacaaacccagctaataaggaagagtctattcctttccatttccagatggaaaaacaagtgattcatgctgagatccaacccttaggtcactggatggatgcaacatttaatattaagactgcatttcattgttatggtgcatgtcagaaatactcttatccatggcaaacatctaagtgcttctttgaaaaagactaccagtatgaaacaggctggggctgtaatcctggtgactgcccaggggttgggactgggtgtactgcttgtggtgtttatcttgataaactaaaatctgtgggaaaggcctataagataatttctttaaaatacactagaaaggtctgcattcagttaggaacagaacaaacgtgcaagcatattgatgcaaatgattgtttagtaacaccatctgtgaaggtttgcatagtgggaacagtttctaaactccaaccatctgatactcttttgttcttaggtccattagaacaagggggggtcatccttaaacaatggtgcacaacatcatgtgcatttggggaccctggtgatatcatgtctactcctagtggtatgaggtgcccagaacacactggatcattcaggaaaatttgtgggtttgccactacaccagtttgtgaatatcaagggaataccatttctggatacaaaagaatgatggcaacaaaagattcattccaatcatttaacttaacagaacctcacatcacaacaaataagcttgaatggattgacccagatgggaatacaagagaccatgtaaaccttgtcttaaatagagatgtttcatttcaggatttaagtgataacccctgtaaagtggacttacacacacaagcaatagaaggggcatggggttctggtgtagggtttacacttacatgtactgtcggattaacagagtgcccaagttttatgacatcaattaaggcatgtgatcttgctatgtgttatggatcaacagtagcaaaccttgccaggggctctaatacagtaaaagtagttggtaagggaggtcattcagggtcttcatttaaatgctgtcatgatacagattgctcctctgagggtctacttgcatcagccccacatcttgagagagtgacaggcttcaatcaaattgattcagataaggtttatgatgatggtgcaccaccttgcacattcaaatgctggttcactaagtcaggtgagtggctccttgggatcttaaacgggaattggattgttgttgtagtgcttgttgtgatactcattctctctatcataatgttcagtgttctgtgccctaggagaggacacaagaaaactgtctaagcattagccgcaaatcccacattagattatatacatatatacatttatgcactttcccatatttagctgcactaagatattaataaactctggttattgactttataagattattatggaactaacctcacttaaaaaaaacaaatactttactcatatataactccatattctcttaccgaggat
"

# ==========================================
# 2. CORE LOGIC (K-mer Distance & Parsing)
# ==========================================
# Simple pure R FASTA parser
parse_fasta <- function(lines) {
  seqs <- list()
  curr_id <- NULL
  curr_seq <- ""
  
  for (line in lines) {
    line <- trimws(line)
    if (line == "") next
    if (startsWith(line, ">")) {
      if (!is.null(curr_id)) seqs[[curr_id]] <- curr_seq
      curr_id <- substring(line, 2)
      curr_seq <- ""
    } else {
      curr_seq <- paste0(curr_seq, line)
    }
  }
  if (!is.null(curr_id)) seqs[[curr_id]] <- curr_seq
  return(seqs)
}

# Rapid K-mer extraction (creates a unique set of k-mers)
get_kmers <- function(seq_string, k = 5) {
  n <- nchar(seq_string)
  if (n < k) return(character(0))
  kmers <- substring(seq_string, 1:(n - k + 1), k:n)
  return(unique(kmers))
}

# Jaccard Distance (0 = identical, 1 = completely different)
jaccard_distance <- function(set1, set2) {
  intersect_len <- length(intersect(set1, set2))
  union_len <- length(union(set1, set2))
  if (union_len == 0) return(1.0)
  return(1.0 - (intersect_len / union_len))
}

# Pre-process references globally so it only happens once
ref_lines <- unlist(strsplit(REFERENCE_FASTA, "\n"))
ref_seqs <- parse_fasta(ref_lines)
ref_kmers <- lapply(ref_seqs, get_kmers)

# ==========================================
# 3. SHINY UI
# ==========================================
ui <- page_sidebar(
  title = "🦠 Mini-Nextclade Fast Detector (R Edition)",
  bslib::input_dark_mode(mode = "light"),
  
  sidebar = sidebar(
    fileInput("fasta_upload", "Upload consensus FASTA", accept = c(".fasta", ".fa", ".fas")),
    hr(),
    h5("Test Data:"),
    markdown("Create a text file named `test.fasta` with this content to test: \n```\n>User_Sample_1\nATGCGTACGTAGCTAGCTAGCTAGCCAGCTAGCTAGCTAGCTAGCTAGCT\n```")
  ),
  
  markdown("Upload a FASTA file. The app uses rapid K-mer distances to find the closest clade and generates a Neighbor-Joining tree natively in R."),
  
  layout_columns(
    card(
      card_header("🔍 Closest Reference Detection"),
      verbatimTextOutput("closest_match")
    ),
    card(
      card_header("🌳 Phylogenetic Tree (Neighbor-Joining)"),
      plotOutput("phylo_tree")
    )
  )
)

# ==========================================
# 4. SHINY SERVER
# ==========================================
server <- function(input, output, session) {
  
  # Reactive function to process the uploaded FASTA
  process_user_fasta <- reactive({
    req(input$fasta_upload)
    
    lines <- readLines(input$fasta_upload$datapath)
    user_seqs <- parse_fasta(lines)
    
    if (length(user_seqs) == 0) return(NULL)
    
    # Calculate k-mers for user sequences
    user_kmers <- lapply(user_seqs, get_kmers)
    return(user_kmers)
  })
  
  # Output: Closest Match Text
  output$closest_match <- renderText({
    user_kmers <- process_user_fasta()
    if (is.null(user_kmers)) return("Awaiting FASTA upload...")
    
    results <- c()
    
    for (user_id in names(user_kmers)) {
      u_kmers <- user_kmers[[user_id]]
      best_match <- NULL
      min_dist <- Inf
      
      for (ref_id in names(ref_kmers)) {
        r_kmers <- ref_kmers[[ref_id]]
        dist <- jaccard_distance(u_kmers, r_kmers)
        
        if (dist < min_dist) {
          min_dist <- dist
          best_match <- ref_id
        }
      }
      
      similarity <- (1.0 - min_dist) * 100
      results <- c(results, sprintf("Sample: %s\nClosest Clade: %s (%.1f%% similarity)\n", 
                                    user_id, best_match, similarity))
    }
    
    return(paste(results, collapse = "\n"))
  })
  
  # Output: Phylogenetic Tree Plot
  output$phylo_tree <- renderPlot({
    user_kmers <- process_user_fasta()
    
    # If no upload, show an empty plot with a message
    if (is.null(user_kmers)) {
      plot(1, type="n", axes=FALSE, xlab="", ylab="")
      text(1, 1, "Upload FASTA to generate tree", cex=1.5)
      return()
    }
    
    # Combine refs and user seqs
    all_kmers <- c(ref_kmers, user_kmers)
    n <- length(all_kmers)
    seq_names <- names(all_kmers)
    
    # Build pairwise distance matrix
    dist_mat <- matrix(0, nrow = n, ncol = n, dimnames = list(seq_names, seq_names))
    
    for (i in 1:(n - 1)) {
      for (j in (i + 1):n) {
        d <- jaccard_distance(all_kmers[[i]], all_kmers[[j]])
        dist_mat[i, j] <- d
        dist_mat[j, i] <- d
      }
    }
    
    # Construct Neighbor-Joining Tree using ape
    tree <- nj(as.dist(dist_mat))
    
    # Plot the tree
    plot(tree, type = "phylogram", cex = 1.2, edge.width = 2, main = "K-mer based NJ Tree")
  })
}

shinyApp(ui = ui, server = server)