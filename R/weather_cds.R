# Client for the Copernicus Climate Data Store (CDS) retrieve API, with httr2 (no keyring, so it
# also works on computing clusters). Adapted from the LIFEPLAN ERA5-Land scripts.

cds_base <- function() getOption("kinos.cds_url", "https://cds.climate.copernicus.eu/api/retrieve/v1")

#' Check the Copernicus Climate Data Store key
#'
#' kinos downloads ERA5-Land and ERA5 from the Copernicus Climate Data Store (CDS). This needs a free
#' CDS account and its personal access token (shown on your CDS profile page), set once:
#'
#' * in the environment variable `CDSAPI_KEY` (e.g. in `~/.Renviron`: `CDSAPI_KEY=<token>`), or
#' * in the file `~/.cdsapirc` with the line `key: <token>` (the file the Python `cdsapi` client uses).
#'
#' The licence of each dataset must also be accepted once on its CDS web page (ERA5-Land
#' time-series: <https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-timeseries>; ERA5
#' time-series: <https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels-timeseries>),
#' otherwise the requests are refused.
#'
#' @return `TRUE` invisibly if a key is found; an error explaining the set-up otherwise.
#' @export
cds_check_key <- function() {
  cds_key()
  invisible(TRUE)
}

cds_key <- function() {
  k <- Sys.getenv("CDSAPI_KEY")
  if (!nzchar(k)) {
    rc <- path.expand("~/.cdsapirc")
    if (file.exists(rc)) {
      line <- grep("^\\s*key\\s*:", readLines(rc, warn = FALSE), value = TRUE)[1]
      if (!is.na(line)) k <- trimws(sub("^\\s*key\\s*:", "", line))
    }
  }
  if (!nzchar(k) || is.na(k))
    stop("No Copernicus Climate Data Store key found. Create a free account at https://cds.climate.copernicus.eu, ",
         "copy the personal access token from your profile page and set it with Sys.setenv(CDSAPI_KEY = \"<token>\") ",
         "(or CDSAPI_KEY=<token> in ~/.Renviron, or 'key: <token>' in ~/.cdsapirc). See ?cds_check_key.",
         call. = FALSE)
  k
}

# Base request with authentication, retries of transient errors and readable error messages
cds_req <- function(path) {
  httr2::request(cds_base()) |>
    httr2::req_url_path_append(path) |>
    httr2::req_headers(`PRIVATE-TOKEN` = cds_key()) |>
    httr2::req_retry(max_tries = 5, backoff = function(i) 15 * i) |>
    httr2::req_timeout(180) |>
    httr2::req_error(body = function(resp) {
      b <- tryCatch(httr2::resp_body_json(resp), error = function(e) NULL)
      if (is.null(b)) return(NULL)
      m <- paste(unlist(b[intersect(c("title", "detail", "message"), names(b))]), collapse = " | ")
      if (grepl("licen[cs]e", m, ignore.case = TRUE))
        m <- paste0(m, " -> accept the dataset licence once on its CDS web page (see ?cds_check_key)")
      m
    })
}

# Submit a request; returns the job id. Vectors that must stay JSON arrays are wrapped in I().
cds_submit <- function(dataset, inputs) {
  resp <- cds_req(paste0("processes/", dataset, "/execution")) |>
    httr2::req_body_json(list(inputs = inputs), auto_unbox = TRUE) |>
    httr2::req_perform()
  httr2::resp_body_json(resp)$jobID
}

# Job status: "accepted", "running", "successful", "failed" or "dismissed"
cds_status <- function(job_id) {
  httr2::resp_body_json(httr2::req_perform(cds_req(paste0("jobs/", job_id))))$status
}

# Error message of a failed job (best effort)
cds_job_error <- function(job_id) {
  resp <- cds_req(paste0("jobs/", job_id, "/results")) |>
    httr2::req_error(is_error = function(resp) FALSE) |>
    httr2::req_perform()
  b <- tryCatch(httr2::resp_body_json(resp), error = function(e) list())
  m <- unlist(b[intersect(c("title", "detail", "traceback"), names(b))])
  if (length(m)) substr(paste(m, collapse = " | "), 1, 500) else paste("HTTP", httr2::resp_status(resp))
}

# Download the result of a successful job to `dest` (via a .part file)
cds_download <- function(job_id, dest) {
  res <- httr2::resp_body_json(httr2::req_perform(cds_req(paste0("jobs/", job_id, "/results"))))
  href <- res$asset$value$href
  if (is.null(href)) stop("No download link in the results of job ", job_id)
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(dest, ".part")
  httr2::request(href) |>
    httr2::req_retry(max_tries = 5, backoff = function(i) 15 * i) |>
    httr2::req_timeout(3600) |>
    httr2::req_perform(path = tmp)
  file.rename(tmp, dest)
  invisible(dest)
}

# Run a set of CDS requests: at most `max_active` queued at a time, polled every `poll` seconds,
# failed requests retried up to `max_tries` times. Job ids are saved in `state_file`, so an
# interrupted run continues with the jobs already queued at the CDS. Requests whose `dest` exists are
# skipped.
#   tasks: data.frame with columns dest (file) and dataset, and a list column inputs
#   api:   functions submit, status, download, error (replaceable in tests)
# Returns tasks with columns status ("done" or "failed") and msg.
cds_run <- function(tasks, state_file, max_active = 8, poll = 30, max_tries = 3,
                    api = getOption("kinos.cds_api", list(submit = cds_submit, status = cds_status,
                                                          download = cds_download, error = cds_job_error))) {
  tasks$job_id <- NA_character_; tasks$status <- "todo"; tasks$tries <- 0L; tasks$msg <- NA_character_
  if (file.exists(state_file)) {
    old <- readRDS(state_file)
    i <- match(tasks$dest, old$dest); k <- !is.na(i)
    tasks$job_id[k] <- old$job_id[i[k]]; tasks$tries[k] <- old$tries[i[k]]
    keep <- k & old$status[i[k]] %in% c("accepted", "running")
    tasks$status[which(k)[keep[k]]] <- old$status[i[k]][keep[k]]
  }
  tasks$status[file.exists(tasks$dest)] <- "done"
  save_state <- function() {
    dir.create(dirname(state_file), recursive = TRUE, showWarnings = FALSE)
    saveRDS(tasks[, c("dest", "job_id", "status", "tries", "msg")], state_file)
  }
  active <- c("accepted", "running")
  fail <- function(i, m) {
    tasks$msg[i] <<- m; tasks$tries[i] <<- tasks$tries[i] + 1L
    tasks$status[i] <<- if (tasks$tries[i] < max_tries) "todo" else "failed"
  }
  repeat {
    n_free <- max(0, max_active - sum(tasks$status %in% active))
    for (i in utils::head(which(tasks$status == "todo"), n_free)) {
      id <- tryCatch(api$submit(tasks$dataset[i], tasks$inputs[[i]]), error = function(e) {
        fail(i, conditionMessage(e)); NA_character_ })
      if (!is.na(id)) { tasks$job_id[i] <- id; tasks$status[i] <- "accepted" }
      else if (grepl("key|licen[cs]e|401|403", tasks$msg[i], ignore.case = TRUE)) {
        save_state(); stop("CDS refused the request: ", tasks$msg[i], call. = FALSE)
      }
    }
    for (i in which(tasks$status %in% active)) {
      st <- tryCatch(api$status(tasks$job_id[i]), error = function(e) NA_character_)
      if (is.na(st)) next
      if (st == "successful") {
        dir.create(dirname(tasks$dest[i]), recursive = TRUE, showWarnings = FALSE)
        err <- tryCatch({ api$download(tasks$job_id[i], tasks$dest[i]); NULL }, error = function(e) conditionMessage(e))
        if (is.null(err)) tasks$status[i] <- "done" else fail(i, err)
      } else if (st %in% c("failed", "dismissed")) {
        fail(i, tryCatch(api$error(tasks$job_id[i]), error = function(e) st))
        msg("CDS request failed (%s): %s", basename(tasks$dest[i]), tasks$msg[i])
      } else tasks$status[i] <- st
    }
    save_state()
    if (!any(tasks$status %in% c(active, "todo"))) break
    msg("CDS: %d done, %d queued or running, %d waiting", sum(tasks$status == "done"),
        sum(tasks$status %in% active), sum(tasks$status == "todo"))
    Sys.sleep(poll)
  }
  tasks
}
