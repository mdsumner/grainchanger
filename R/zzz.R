
# https://stackoverflow.com/a/70722230
.onLoad = function(libname, pkgname) {
   a <- c("g_raster",  "nm_agg_mean", "torus_20", "torus_5", 
     "wm_mean_dat", "wm_shei_dat", "wm_user_dat", "cat_ls", "cont_ls")
   for (rastername in a) {
   f0 <- 
     function() {
       terra::rast(system.file(sprintf("raster/%s.tif", rastername), package = "grainchanger"))
     }
  makeActiveBinding(rastername,    f0, topenv())
}
}

