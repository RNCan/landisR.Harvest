# Synthetic *preplanned* interleaved events on disjoint sites. The native
# planner is not being qualified by this test. R/Rcpp required.
local({
  ns <- function(x) getFromNamespace(x,"landisR.harvest")
  groups <- ns(".harvest_ordered_event_groups")
  apply_plan <- ns(".harvest_apply_plan_e4d")
  e <- data.frame(Prescription=c("A","A","B","A","A","A"),
                  treatment=c("A","A","B","A","A2","A2"))
  stopifnot(identical(groups(e),list(1:2,3L,4L,5:6)),identical(groups(e[FALSE,]),list()))
  e$treatment[2] <- NA_character_
  stopifnot(inherits(try(groups(e),silent=TRUE),"try-error"))
  grid <- data.frame(cell_id=1:4,row=1L,col=1:4,active=TRUE)
  pr <- landisR::landis_build_landscape(grid,duration=20L,cell_length=100,
                                       species=data.frame(species="PINE"))
  sim <- landisR::landis_initialize(pr)
  sim <- landisR::landis_apply(sim,landisR::landis_update(cohorts=data.frame(
    cell_id=1:4,species="PINE",age=40L,biomass=1000)))
  ev <- data.frame(Prescription=c("A","B","A","A"),treatment=c("A","B","A","A2"),
                   prescription_row=c(1L,2L,1L,1L))
  ev$cells <- I(as.list(1:4))
  plan <- list(year=10L,events=ev,prescriptions=data.frame(allocated_sites=c(3L,1L)),
               history=NULL,landis_rng_offset_end=0)
  rule <- function(f)data.frame(species="PINE",age_min=1L,age_max=100L,fraction=f)
  rules <- list(A=list(rules=rule(.25),plant="PINE"),
                B=list(rules=rule(.50),prevent_establishment=TRUE),A2=rule(.75))
  input <- sim;input$pnet_callback_journal <- TRUE
  run <- function(batch)apply_plan(input,plan,rules,"landis_compatible",batch=batch)
  a <- run(TRUE); b <- run(FALSE)
  stopifnot(identical(a$cohort_requests,b$cohort_requests),
    identical(a$cohort_requests$visit,1:4),identical(a$cohort_requests$cell_id,1:4),
    identical(a$cohort_requests$prescription,c("A","B","A","A2")),
    identical(a$cohort_requests$requested,c(250L,500L,250L,750L)),
    identical(a$events$HarvestedSites,rep(1L,4)),
    identical(as.numeric(a$events$MgBiomassRemoved),c(2.5,5,2.5,7.5)),
    identical(unname(lapply(a$events$plant_species,as.character)),list("PINE",character(),"PINE",character())),
    identical(as.integer(a$simulation$establishment$planting$cell_id),c(1L,3L)),
    identical(a$simulation$establishment$excluded_cells,2L))
  cohorts <- function(s){z<-landisR::landis_state(s,"cohorts");z<-z[order(z$cell_id),];rownames(z)<-NULL;z}
  stopifnot(identical(cohorts(a$simulation),cohorts(b$simulation)),
            identical(as.numeric(cohorts(a$simulation)$biomass),c(750,500,750,250)))
  # The unflagged path uses the old grouping and has no journal. With a single
  # treatment per prescription, both modes should give identical final cohorts.
  p <- plan;p$events$treatment[4] <- "A";simple <- list(A=rule(.25),B=rule(.50))
  legacy <- apply_plan(sim,p,simple,"landis_compatible")
  opt <- apply_plan(input,p,simple,"landis_compatible")
  stopifnot(is.null(legacy$cohort_requests),identical(cohorts(legacy$simulation),cohorts(opt$simulation)),
            identical(legacy$events$HarvestedSites,opt$events$HarvestedSites),
            identical(legacy$events$MgBiomassRemoved,opt$events$MgBiomassRemoved),
            identical(legacy$simulation$landis_rng,opt$simulation$landis_rng))
  # Preserve the revisite guard; PlantOnly is now an explicitly supported candidate.
  p$events$cells[[4L]] <- 1L
  stopifnot(grepl("revisits",tryCatch(apply_plan(input,p,simple,"landis_compatible"),error=conditionMessage),fixed=TRUE))
  # A-only PlantOnly (zero quota credit) with no biomass allocations.
  only <- plan; only$events <- plan$events[c(1L,3L),,drop=FALSE]
  only$prescriptions <- data.frame(allocated_sites=0L)
  only$events$prescription_row <- 1L
  simple$A <- list(rules="PlantOnly",plant="PINE")
  a <- apply_plan(input,only,simple,"landis_compatible")
  b <- apply_plan(sim,only,simple,"landis_compatible")
  stopifnot(nrow(a$cohort_requests)==0L,all(a$events$HarvestedSites==0L),
    all(a$events$MgBiomassRemoved==0),identical(cohorts(a$simulation),cohorts(sim)),
    identical(cohorts(a$simulation),cohorts(b$simulation)),
    identical(a$simulation$establishment,b$simulation$establishment),
    identical(a$simulation$landis_rng,b$simulation$landis_rng),
    identical(a$simulation$establishment$planting$cell_id,c(1L,3L)))
})
