rm(list = ls())



# ------------------------------------------------------------------------------

# RUTAS POR DEFECTO

# ------------------------------------------------------------------------------



RUTA_PROXIMAL <- r"(C:\Users\julia\OneDrive\Escritorio\Universidad\Biología\4º\TFG\Huesos procesados\Petinomys\Petinomys_Scapula_pos.obj)"

RUTA_PROXIMAL <- normalizePath(RUTA_PROXIMAL, winslash = "/")





RUTA_DISTAL <- r"(C:\Users\julia\OneDrive\Escritorio\Universidad\Biología\4º\TFG\Huesos procesados\Petinomys\Petinomys_Humerus_pos.obj)"

RUTA_DISTAL <- normalizePath(RUTA_DISTAL, winslash = "/")





RUTA_AXES <- r"(C:\Users\julia\OneDrive\Escritorio\Universidad\Biología\4º\TFG\Huesos procesados\Petinomys\Joint_axes_Petinomys.obj)"

RUTA_AXES <- normalizePath(RUTA_AXES, winslash = "/")



# ------------------------------------------------------------------------------

# 0. CONFIGURACIÓN

# ------------------------------------------------------------------------------

options(rgl.useNULL = TRUE)



install_if_missing <- function(packages) {
  
  for (p in packages) {
    
    if (!require(p, character.only = TRUE)) {
      
      install.packages(p, dependencies = TRUE)
      
      library(p, character.only = TRUE)
      
    }
    
  }
  
}

install_if_missing(c("shiny", "rgl", "bslib", "Rvcg"))



clamp01 <- function(x) {
  
  x <- suppressWarnings(as.numeric(x))
  
  if (is.na(x) || is.null(x) || length(x) == 0) return(1)
  
  max(0, min(1, x))
  
}



load_mesh <- function(path) {
  
  if (!file.exists(path)) {
    
    stop(paste("No se encontró el archivo OBJ:", path), call. = FALSE)
    
  }
  
  Rvcg::vcgImport(path, readcolor = TRUE)
  
}



# Devuelve la ruta del archivo subido si existe; si no, la ruta por defecto

get_input_or_default_path <- function(file_input, default_path) {
  
  if (!is.null(file_input) && !is.null(file_input$datapath) && nzchar(file_input$datapath)) {
    
    return(file_input$datapath)
    
  }
  
  default_path
  
}



prepare_meshes <- function(path_prox, path_dist, path_axes) {
  
  m_prox_raw <- load_mesh(path_prox)
  
  m_dist_raw <- load_mesh(path_dist)
  
  m_axes_raw <- load_mesh(path_axes)
  
  
  
  # Vértices del JointAxes como matriz n x 3
  
  verts_axes <- t(m_axes_raw$vb[1:3, , drop = FALSE])
  
  
  
  # --------------------------------------------------------------------------
  
  # ÍNDICES FIJOS DEL TEMPLATE JointAxes
  
  # --------------------------------------------------------------------------
  
  tip_x_id <- 61
  
  tip_y_id <- 122
  
  tip_z_id <- 183
  
  
  
  base_x_ids <- 1:20
  
  base_y_ids <- 62:81
  
  base_z_ids <- 123:142
  
  
  
  # --------------------------------------------------------------------------
  
  # CENTROS DE BASE Y PUNTAS
  
  # --------------------------------------------------------------------------
  
  base_x <- colMeans(verts_axes[base_x_ids, , drop = FALSE])
  
  base_y <- colMeans(verts_axes[base_y_ids, , drop = FALSE])
  
  base_z <- colMeans(verts_axes[base_z_ids, , drop = FALSE])
  
  
  
  tip_x <- verts_axes[tip_x_id, ]
  
  tip_y <- verts_axes[tip_y_id, ]
  
  tip_z <- verts_axes[tip_z_id, ]
  
  
  
  # --------------------------------------------------------------------------
  
  # EJES DIRECTORES = punta - centro de base
  
  # --------------------------------------------------------------------------
  
  Xraw <- tip_x - base_x
  
  Yraw <- tip_y - base_y
  
  Zraw <- tip_z - base_z
  
  
  
  Xraw <- Xraw / sqrt(sum(Xraw^2))
  
  Yraw <- Yraw / sqrt(sum(Yraw^2))
  
  Zraw <- Zraw / sqrt(sum(Zraw^2))
  
  
  
  # --------------------------------------------------------------------------
  
  # ORIGEN = punto de mínima distancia a las 3 rectas
  
  # recta_i: p = base_i + t * dir_i
  
  # --------------------------------------------------------------------------
  
  I3 <- diag(3)
  
  
  
  A <- (I3 - Xraw %o% Xraw) +
    
    (I3 - Yraw %o% Yraw) +
    
    (I3 - Zraw %o% Zraw)
  
  
  
  b <- (I3 - Xraw %o% Xraw) %*% base_x +
    
    (I3 - Yraw %o% Yraw) %*% base_y +
    
    (I3 - Zraw %o% Zraw) %*% base_z
  
  
  
  origin <- solve(A, b)
  
  origin <- as.numeric(origin)
  
  
  
  # --------------------------------------------------------------------------
  
  # ROTACIÓN ORTONORMAL MÁS CERCANA (mejor que Gram-Schmidt)
  
  # --------------------------------------------------------------------------
  
  M0 <- cbind(Xraw, Yraw, Zraw)
  
  sv <- svd(M0)
  
  R_axes_to_world <- sv$u %*% t(sv$v)
  
  
  
  # Asegurar sistema dextrógiro
  
  if (det(R_axes_to_world) < 0) {
    
    sv$u[, 3] <- -sv$u[, 3]
    
    R_axes_to_world <- sv$u %*% t(sv$v)
    
  }
  
  
  
  # Pasar de coords globales a coords locales del JointAxes
  
  # p_local = t(R) %*% (p_global - origin)
  
  M_align <- diag(4)
  
  M_align[1:3, 1:3] <- t(R_axes_to_world)
  
  M_align[1:3, 4] <- -t(R_axes_to_world) %*% origin
  
  
  
  # Aplicar transformación
  
  m_prox <- m_prox_raw
  
  m_prox$vb <- M_align %*% m_prox$vb
  
  m_prox <- Rvcg::vcgUpdateNormals(m_prox)
  
  
  
  m_dist <- m_dist_raw
  
  m_dist$vb <- M_align %*% m_dist$vb
  
  m_dist <- Rvcg::vcgUpdateNormals(m_dist)
  
  
  
  m_axes <- m_axes_raw
  
  m_axes$vb <- M_align %*% m_axes$vb
  
  m_axes <- Rvcg::vcgUpdateNormals(m_axes)
  
  
  
  list(
    
    proximal = m_prox,
    
    distal   = m_dist,
    
    axes     = m_axes
    
  )
  
}



mat_proximal <- list(color = "#D3D3D3", specular = "black", shininess = 0)

mat_distal   <- list(color = "#ADD8E6", specular = "black", shininess = 0)





# Con options see puede modificar el límite de peso de los archivos que añades:

options(shiny.maxRequestSize = 90 * 1024^2)



# ------------------------------------------------------------------------------

# 1. UI

# ------------------------------------------------------------------------------



ui <- page_fillable(
  
  tags$head(
    
    tags$style(HTML("

      .overlay-panel {

        background: rgba(255, 255, 255, 0.9);

        padding: 10px;

        border-radius: 8px;

        box-shadow: 0 4px 12px rgba(0,0,0,0.3);

        z-index: 10;

      }

      .path-note {

        font-size: 9px;

        color: #666;

        margin-top: -6px;

        margin-bottom: 8px;

        word-break: break-all;

      }

    "))
    
  ),
  
  
  
  div(
    
    style = "position:absolute; left:350px; width:calc(100vw - 350px); height:100vh;",
    
    rglwidgetOutput("main_scene", width = "100%", height = "100%")
    
  ),
  
  
  
  absolutePanel(
    
    top = 20, left = 20, width = 350, class = "overlay-panel",
    
    style = "max-height: calc(100vh - 40px); overflow-y: auto; overflow-x: hidden;"
    
    ,
    
    
    
    h5("Archivos OBJ"),
    
    fileInput("prox_obj", "Hueso proximal (.obj)", accept = ".obj"),
    
    fileInput("dist_obj", "Hueso distal (.obj)", accept = ".obj"),
    
    fileInput("axes_obj", "Joint axes (.obj)", accept = ".obj"),
    
    
    
    tags$hr(),
    
    
    
    h5("Rotación/Traslación inicial"),
    
    div(style = "font-size: 12px;",
        
        fluidRow(
          
          column(4, numericInput("init_rot_x", tags$span("Rot X (Flex./Exten.)", style = "color:blue;"), 0)),
          
          column(4, numericInput("init_rot_y", tags$span("Rot Y (Abducc./Aducc:)", style = "color:green;"), 0)),
          
          column(4, numericInput("init_rot_z", tags$span("Rot Z (Rot_int./Rot_ext.)", style = "color:red;"), 0))
          
        )
        
    ),
    
    fluidRow(
      
      column(4, numericInput("init_trans_x", tags$span("Tr X", style = "color:blue;"), 0)),
      
      column(4, numericInput("init_trans_y", tags$span("Tr Y", style = "color:green;"), 0)),
      
      column(4, numericInput("init_trans_z", tags$span("Tr Z", style = "color:red;"), 0))
      
    ),
    
    
    
    tags$hr(),
    
    
    
    h5("Control de Archivo CSV"),
    
    fileInput("csv_file", "Cargar CSV (6 columnas)", accept = ".csv"),
    
    fluidRow(
      
      column(6, actionButton("prev_btn", "⬅ Anterior",  width = "100%")),
      
      column(6, actionButton("next_btn", "Siguiente ➡", width = "100%"))
      
    ),
    
    tags$hr(),
    
    
    
    h5("Rotación/Traslación"),
    
    div(style = "font-size: 12px;",
        
        fluidRow(
          
          # CORREGIDO: IDs cambiados de 'init_rot_*' a 'rot_*' para evitar colisiones y valores NULL
          
          column(4, numericInput("rot_x", tags$span("Rot X (Flex./Exten.)", style = "color:blue;"), 0)),
          
          column(4, numericInput("rot_y", tags$span("Rot Y (Abducc./Aducc:)", style = "color:green;"), 0)),
          
          column(4, numericInput("rot_z", tags$span("Rot Z (Rot_int./Rot_ext.)", style = "color:red;"), 0))
          
        )),
    
    fluidRow(
      
      column(4, numericInput("trans_x", tags$span("Tr X", style = "color:blue;"), 0)),
      
      column(4, numericInput("trans_y", tags$span("Tr Y", style = "color:green;"), 0)),
      
      column(4, numericInput("trans_z", tags$span("Tr Z", style = "color:red;"), 0))
      
    ),
    
    tags$hr(),
    
    
    
    h5("Opacidad de los huesos"),
    
    fluidRow(
      
      column(6, numericInput("alpha_prox", "Alpha hueso proximal", value = 1, min = 0, max = 1, step = 0.1)),
      
      column(6, numericInput("alpha_dist", "Alpha hueso distal",   value = 1, min = 0, max = 1, step = 0.1))
      
    ),
    
    
    
    checkboxInput("show_axes", "Mostrar joint axes", value = TRUE),
    
    
    
    tags$hr(),
    
    h5("Fijar vista"),
    
    checkboxInput(
      
      "lock_view",
      
      "Mantener ángulo, posición y zoom entre cambios",
      
      value = FALSE
      
    )
    
  )
  
)



# ------------------------------------------------------------------------------

# 2. SERVER

# ------------------------------------------------------------------------------

server <- function(input, output, session) {
  
  
  
  csv_data <- reactiveVal(NULL)
  
  current_row <- reactiveVal(1)
  
  
  
  camera_state <- reactiveVal(NULL)
  
  redraw_token <- reactiveVal(0)
  
  par3d_request_id <- reactiveVal(0)
  
  
  
  trigger_redraw <- function() {
    
    redraw_token(isolate(redraw_token()) + 1)
    
  }
  
  
  
  update_ui <- function(row, df) {
    
    updateNumericInput(session, "rot_x", value = as.numeric(df[row, 1]))
    
    updateNumericInput(session, "rot_y", value = as.numeric(df[row, 2]))
    
    updateNumericInput(session, "rot_z", value = as.numeric(df[row, 3]))
    
    
    
    updateNumericInput(session, "trans_x", value = as.numeric(df[row, 4]) / 10)
    
    updateNumericInput(session, "trans_y", value = as.numeric(df[row, 5]) / 10)
    
    updateNumericInput(session, "trans_z", value = as.numeric(df[row, 6]) / 10)
    
  }
  
  
  
  # Mallas reactivas: usan archivos subidos si existen; si no, usan las rutas por defecto
  
  meshes_ready <- reactive({
    
    path_prox <- get_input_or_default_path(input$prox_obj, RUTA_PROXIMAL)
    
    path_dist <- get_input_or_default_path(input$dist_obj, RUTA_DISTAL)
    
    path_axes <- get_input_or_default_path(input$axes_obj, RUTA_AXES)
    
    
    
    prepare_meshes(path_prox, path_dist, path_axes)
    
  })
  
  
  
  observeEvent(input$csv_file, {
    
    req(input$csv_file)
    
    df <- read.csv(input$csv_file$datapath, header = FALSE)
    
    df <- as.data.frame(lapply(df, as.numeric))
    
    
    
    validate(
      
      need(ncol(df) == 6, "El CSV debe tener exactamente 6 columnas.")
      
    )
    
    
    
    csv_data(df)
    
    current_row(1)
    
    update_ui(1, df)
    
  })
  
  
  
  observeEvent(input$prev_btn, {
    
    req(csv_data())
    
    if (current_row() > 1) {
      
      current_row(current_row() - 1)
      
      update_ui(current_row(), csv_data())
      
    }
    
  })
  
  
  
  observeEvent(input$next_btn, {
    
    req(csv_data())
    
    if (current_row() < nrow(csv_data())) {
      
      current_row(current_row() + 1)
      
      update_ui(current_row(), csv_data())
      
    }
    
  })
  
  
  
  plot_params <- reactive({
    
    list(
      
      init_rot_x   = input$init_rot_x,
      
      init_rot_y   = input$init_rot_y,
      
      init_rot_z   = input$init_rot_z,
      
      init_trans_x = input$init_trans_x,
      
      init_trans_y = input$init_trans_y,
      
      init_trans_z = input$init_trans_z,
      
      
      
      rot_x        = input$rot_x,
      
      rot_y        = input$rot_y,
      
      rot_z        = input$rot_z,
      
      trans_x      = input$trans_x,
      
      trans_y      = input$trans_y,
      
      trans_z      = input$trans_z,
      
      alpha_prox   = input$alpha_prox,
      
      alpha_dist   = input$alpha_dist,
      
      show_axes    = input$show_axes,
      
      lock_view    = input$lock_view
      
    )
    
  })
  
  
  
  # Redibujar también cuando cambien los OBJ
  
  observeEvent(
    
    list(
      
      plot_params(),
      
      input$prox_obj,
      
      input$dist_obj,
      
      input$axes_obj
      
    ),
    
    ignoreInit = FALSE,
    
    {
      
      if (isTRUE(input$lock_view) && length(rgl.dev.list()) > 0) {
        
        new_id <- isolate(par3d_request_id()) + 1
        
        par3d_request_id(new_id)
        
        
        
        shinyGetPar3d(
          
          c("userMatrix", "zoom", "FOV"),
          
          session = session,
          
          tag = new_id
          
        )
        
      } else {
        
        trigger_redraw()
        
      }
      
    }
    
  )
  
  
  
  observeEvent(input$par3d, ignoreInit = TRUE, {
    
    req(isTRUE(input$lock_view))
    
    req(!is.null(input$par3d$userMatrix))
    
    
    
    response_id <- as.character(input$par3d$tag)
    
    current_id  <- as.character(par3d_request_id())
    
    
    
    if (!identical(response_id, current_id)) return()
    
    
    
    cam <- list(
      
      userMatrix = matrix(unlist(input$par3d$userMatrix), 4, 4),
      
      zoom = if (!is.null(input$par3d$zoom)) as.numeric(unlist(input$par3d$zoom)) else NULL,
      
      FOV  = if (!is.null(input$par3d$FOV))  as.numeric(unlist(input$par3d$FOV))  else NULL
      
    )
    
    
    
    camera_state(cam)
    
    trigger_redraw()
    
  })
  
  
  
  output$main_scene <- renderRglwidget({
    
    redraw_token()
    
    
    
    vals   <- isolate(plot_params())
    
    cam    <- isolate(camera_state())
    
    meshes <- meshes_ready()
    
    
    
    init_rot_x <- suppressWarnings(as.numeric(vals$init_rot_x))
    
    init_rot_y <- suppressWarnings(as.numeric(vals$init_rot_y))
    
    init_rot_z <- suppressWarnings(as.numeric(vals$init_rot_z))
    
    
    
    init_trans_x <- suppressWarnings(as.numeric(vals$init_trans_x))
    
    init_trans_y <- suppressWarnings(as.numeric(vals$init_trans_y))
    
    init_trans_z <- suppressWarnings(as.numeric(vals$init_trans_z))
    
    
    
    rot_x_apse <- suppressWarnings(as.numeric(vals$rot_x))
    
    rot_y_apse <- suppressWarnings(as.numeric(vals$rot_y))
    
    rot_z_apse <- suppressWarnings(as.numeric(vals$rot_z))
    
    
    
    trans_x_apse <- suppressWarnings(as.numeric(vals$trans_x))
    
    trans_y_apse <- suppressWarnings(as.numeric(vals$trans_y))
    
    trans_z_apse <- suppressWarnings(as.numeric(vals$trans_z))
    
    
    
    if (is.na(init_rot_x)) init_rot_x <- 0
    
    if (is.na(init_rot_y)) init_rot_y <- 0
    
    if (is.na(init_rot_z)) init_rot_z <- 0
    
    
    
    if (is.na(init_trans_x)) init_trans_x <- 0
    
    if (is.na(init_trans_y)) init_trans_y <- 0
    
    if (is.na(init_trans_z)) init_trans_z <- 0
    
    
    
    if (is.na(rot_x_apse)) rot_x_apse <- 0
    
    if (is.na(rot_y_apse)) rot_y_apse <- 0
    
    if (is.na(rot_z_apse)) rot_z_apse <- 0
    
    
    
    if (is.na(trans_x_apse)) trans_x_apse <- 0
    
    if (is.na(trans_y_apse)) trans_y_apse <- 0
    
    if (is.na(trans_z_apse)) trans_z_apse <- 0
    
    
    
    alpha_prox <- clamp01(vals$alpha_prox)
    
    alpha_dist <- clamp01(vals$alpha_dist)
    
    show_axes  <- isTRUE(vals$show_axes)
    
    lock_view  <- isTRUE(vals$lock_view)
    
    
    
    rot_x_total <- init_rot_x + rot_x_apse
    
    rot_y_total <- init_rot_y + rot_y_apse
    
    rot_z_total <- init_rot_z + rot_z_apse
    
    
    
    ui_trans_x <- init_trans_x + trans_x_apse
    
    ui_trans_y <- init_trans_y + trans_y_apse
    
    ui_trans_z <- init_trans_z + trans_z_apse
    
    
    
    ax <- -rot_x_total * pi / 180
    
    ay <- -rot_y_total * pi / 180
    
    az <- -rot_z_total * pi / 180
    
    
    
    R <- rotationMatrix(ax, 1, 0, 0) %*%
      
      rotationMatrix(ay, 0, 1, 0) %*%
      
      rotationMatrix(az, 0, 0, 1)
    
    
    
    trans_x_total <- ui_trans_x
    
    trans_y_total <- ui_trans_y
    
    trans_z_total <- ui_trans_z
    
    
    
    T <- translationMatrix(trans_x_total, trans_y_total, trans_z_total)
    
    M <- T %*% R
    
    
    
    prox_final <- meshes$proximal
    
    dist_final <- transform3d(meshes$distal, M)
    
    axes_final <- transform3d(meshes$axes, M)
    
    
    
    if (length(rgl.dev.list()) > 0) close3d()
    
    
    
    open3d(useNULL = TRUE)
    
    bg3d("white")
    
    par3d(FOV = 0)
    
    
    
    shade3d(
      
      prox_final,
      
      color = mat_proximal$color,
      
      alpha = alpha_prox,
      
      specular = mat_proximal$specular,
      
      shininess = mat_proximal$shininess
      
    )
    
    
    
    shade3d(
      
      dist_final,
      
      color = mat_distal$color,
      
      alpha = alpha_dist,
      
      specular = mat_distal$specular,
      
      shininess = mat_distal$shininess
      
    )
    
    
    
    if (show_axes) {
      
      n_verts <- ncol(axes_final$vb)
      
      cols <- rep("gray", n_verts)
      
      cols[1:61] <- "blue"
      
      cols[62:122] <- "green"
      
      cols[123:183] <- "red"
      
      shade3d(axes_final, color = cols, specular = "black", shininess = 0)
      
    }
    
    
    
    if (lock_view && !is.null(cam)) {
      
      par3d(FOV = 0)
      
      if (!is.null(cam$zoom))       par3d(zoom = cam$zoom)
      
      if (!is.null(cam$userMatrix)) par3d(userMatrix = cam$userMatrix)
      
    }
    
    
    
    par3d(FOV = 0)
    
    
    
    rglwidget()
    
  })
  
  
  
  session$onSessionEnded(function() {
    
    if (length(rgl.dev.list()) > 0) close3d()
    
  })
  
}



shinyApp(ui = ui, server = server)
