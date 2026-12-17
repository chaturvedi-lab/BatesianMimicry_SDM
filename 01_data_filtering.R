library(dplyr); library(tidyr); library(ggplot2); library(lubridate); library(purrr); library(broom)
species_keep <- c("Battus philenor","Papilio glaucus","Papilio troilus","Papilio polyxenes","Limenitis arthemis astyanax")
model_species <- species_keep[1]; mimic_species <- species_keep[-1]
species_colors <- c("Battus philenor"="royalblue","Papilio glaucus"="magenta","Papilio troilus"="orange","Papilio polyxenes"="firebrick","Limenitis arthemis astyanax"="olivedrab")
theme_set(theme_classic(base_size=12)+theme(strip.text=element_text(size=12),axis.text=element_text(size=10),legend.text=element_text(size=10)))
italic_species <- function(x) parse(text=paste0("italic('",gsub("'","",x),"')"))
write_table <- function(x, name, folder) write.csv(x,file.path(folder,name),row.names=FALSE)

raw_file_1 <- "NABA Count Data Part 1(1).csv"
raw_file_2 <- "NABA Count Data Part 2(1).csv"
start_year <- 1990L
end_year <- 2023L
min_party_hours <- 7.5
max_party_hours <- 70
min_circle_years <- 5L             # years represented by any focal species
min_circle_bins <- 3L              # distinct 5-year bins represented
min_species_years <- 3L            # years with a detection of a species in circle
min_mean_annual_rate <- 0.10       # mean detected individuals / party-hour, per species-circle
min_species_bin_count <- 30        # observed individuals for species per 5-year bin
min_dates_species_bin <- 3L        # unique survey dates for quantiles
min_dates_species_circle_bin <- 3L # dates for matched circle/bin estimates
min_individuals_species_circle_bin <- 10
min_matched_circles_bin <- 3L      # minimum independent circles in pair/bin

dir.create("01_Filtering",showWarnings=FALSE)
stopifnot(file.exists(raw_file_1), file.exists(raw_file_2))
raw <- dplyr::bind_rows(read.csv(raw_file_1, stringsAsFactors=FALSE),
                        read.csv(raw_file_2, stringsAsFactors=FALSE))
required <- c("CountName", "State", "Date", "ScientificName", "NumSeen", "Party_Hours")
stopifnot(all(required %in% names(raw)))
parse_date <- function(x) {
  if (inherits(x, "Date")) return(x)
  as.Date(suppressWarnings(lubridate::parse_date_time(as.character(x), orders=c("mdy", "ymd", "dmy"))))
}
raw_focal <- raw %>%
  mutate(ScientificName = if_else(ScientificName == "Papilio polyxenes coloro", "Papilio polyxenes", ScientificName),
         Date=parse_date(Date), NumSeen=suppressWarnings(as.numeric(NumSeen)),
         Party_Hours=suppressWarnings(as.numeric(Party_Hours)),
         State=trimws(as.character(State)), CountName=trimws(as.character(CountName)),
         CircleID=paste(State, CountName, sep=" :: "),
         Year=lubridate::year(Date), Month=lubridate::month(Date), DOY=lubridate::yday(Date),
         Bin5=start_year + 5L * floor((Year-start_year)/5L)) %>%
  filter(ScientificName %in% species_keep, !is.na(Date), between(Year, start_year, end_year),
         !is.na(NumSeen), NumSeen >= 0, !is.na(Party_Hours), Party_Hours > 0,
         nzchar(CountName), nzchar(State))
dup_audit <- raw_focal %>% count(CircleID, Date, ScientificName, name="n_rows") %>% filter(n_rows>1)
write.csv(dup_audit, "01_Filtering/duplicate_audit.csv", row.names=FALSE)
clean <- raw_focal %>%
  group_by(CircleID, State, CountName, Date, Year, Month, DOY, Bin5, ScientificName) %>%
  dplyr::summarise(NumSeen=mean(NumSeen), Party_Hours=mean(Party_Hours), .groups="drop") %>%
  filter(between(Party_Hours, min_party_hours, max_party_hours)) %>%
  mutate(rate=NumSeen/Party_Hours)
# Event table covers focal-positive dates ONLY; not all NABA survey dates.
events <- clean %>% distinct(CircleID, Date, Year, Month, Bin5)
cat("Rows after party-hour filtering:", nrow(clean), "\n")
circle_quality <- events %>% group_by(CircleID) %>%
  dplyr::summarise(n_years=n_distinct(Year), n_bins=n_distinct(Bin5),
                   n_dates=n(), .groups="drop") %>%
  mutate(keep=n_years >= min_circle_years & n_bins >= min_circle_bins)
clean_repeat <- clean %>% semi_join(circle_quality %>% filter(keep), by="CircleID")
annual_quality <- clean_repeat %>% group_by(CircleID, ScientificName, Year) %>%
  dplyr::summarise(annual_count=sum(NumSeen),
                   # Party-hours appear once per survey date/species after deduplication
                   annual_hours=sum(Party_Hours),
                   annual_rate=annual_count/annual_hours, .groups="drop")
species_circle_quality <- annual_quality %>% group_by(CircleID, ScientificName) %>%
  dplyr::summarise(n_species_years=n_distinct(Year),
                   mean_annual_count=mean(annual_count),
                   mean_annual_rate=mean(annual_rate), .groups="drop") %>%
  mutate(keep=n_species_years >= min_species_years & mean_annual_rate >= min_mean_annual_rate)
filtered <- clean_repeat %>% semi_join(species_circle_quality %>% filter(keep),
                                      by=c("CircleID", "ScientificName"))
write.csv(circle_quality, "01_Filtering/circle_quality.csv", row.names=FALSE)
write.csv(species_circle_quality, "01_Filtering/species_circle_quality.csv", row.names=FALSE)
# Attach circle-level coordinates before exporting the quality-filtered records.
# Coordinates are summarized from the original focal records so they survive
# the species/date aggregation above. Match the geographic analysis convention.
lat_candidates_export <- c("Lat", "Latitude", "latitude", "LAT", "lat")
lon_candidates_export <- c("Lng", "Lon", "Long", "Longitude", "longitude", "LON", "lon", "lng")
lat_col_export <- intersect(lat_candidates_export, names(raw_focal))[1]
lon_col_export <- intersect(lon_candidates_export, names(raw_focal))[1]
if (is.na(lat_col_export) || is.na(lon_col_export)) {
  stop("Cannot add lat/lon: no recognized coordinate columns in the raw data. Available: ",
       paste(names(raw_focal), collapse=", "))
}
coords_export <- raw_focal %>%
  transmute(CircleID,
            lat=suppressWarnings(as.numeric(.data[[lat_col_export]])),
            lon=suppressWarnings(as.numeric(.data[[lon_col_export]]))) %>%
  filter(is.finite(lat), is.finite(lon),
         between(lat, -90, 90), between(lon, -180, 180)) %>%
  group_by(CircleID) %>%
  summarise(lat=median(lat), lon=median(lon), .groups="drop")
filtered <- filtered %>% left_join(coords_export, by="CircleID")
write.csv(filtered, "filtered_five_species.csv", row.names=FALSE)
cat("Filtered records:", nrow(filtered), "; circles:", n_distinct(filtered$CircleID), "\n")
if (!nrow(filtered)) stop("No records retained: relax quality thresholds after inspecting quality CSVs")
stages <- tibble(stage=c("Raw focal records","Effort and duplicate filters","Repeated circles","Species-circle abundance filters"),n_records=c(nrow(raw_focal),nrow(clean),nrow(clean_repeat),nrow(filtered)),n_circles=c(n_distinct(raw_focal$CircleID),n_distinct(clean$CircleID),n_distinct(clean_repeat$CircleID),n_distinct(filtered$CircleID)))
write_table(stages,"Table_S1_Filtering.csv","01_Filtering")
p <- stages %>% pivot_longer(c(n_records,n_circles),names_to="measure",values_to="value") %>% ggplot(aes(stage,value,fill=measure))+geom_col(position="dodge")+facet_wrap(~measure,scales="free_y",labeller=as_labeller(c(n_records="Records",n_circles="Circles")))+scale_fill_manual(values=c(n_records="grey40",n_circles="royalblue"),guide="none")+labs(x=NULL,y="Number retained")+theme(axis.text.x=element_text(angle=25,hjust=1))
ggsave("01_Filtering/Figure_S1_Filtering.pdf",p,width=10,height=4.5)
