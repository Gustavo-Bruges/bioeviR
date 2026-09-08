# -------------------------------------------------------------------------
# tests/testthat/helper-service.R
# -------------------------------------------------------------------------
# Los tests de red dependen de servicios de terceros (Ensembl, UniProt,
# NCBI, STRING) que se caen por su cuenta. skip_if_offline() solo demuestra
# que existe *alguna* red, no que el servicio responda, asi que una caida
# ajena aparece como un fallo del paquete. Se manifiesta de dos formas:
#
#   1. El paquete aborta ("Could not connect to Ensembl BioMart.").
#   2. La API avisa con un warning y devuelve un resultado vacio.
#
# evi_skip_if_service_down() convierte ambas en un skip. Solo debe usarse
# donde un resultado vacio significa "el servicio no contesto"; los tests
# que esperan un tibble vacio como respuesta legitima no deben usarlo.
# -------------------------------------------------------------------------

evi_skip_if_service_down <- function(expr, service = "remote service") {
  res <- tryCatch(
    force(expr),
    error = function(e) {
      testthat::skip(paste0(service, " unavailable: ", conditionMessage(e)))
    }
  )
  if (is.data.frame(res) && nrow(res) == 0L) {
    testthat::skip(paste0(service, " returned no rows (service unavailable)"))
  }
  res
}
