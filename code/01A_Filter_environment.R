setwd("C:\Users\amjos\OneDrive\Desktop\Phanerozoic_Alpha_Diversity")
#if this code needs to be run separately then uncomment the line below
#otherwise this code is embedded in 01_PBDB_download
#load("data/pdbd_Sep2026.RData")

################################################################################
#filter the environments
#check the list of all depositional environments recorded

levels(factor((dat$environment)))

#remove the terrestrial and freshwater environments
omitEnv <- c(
  # Freshwater
  "crater lake",
  "fluvial-lacustrine indet.",
  "lacustrine - large",
  "lacustrine - small",
  "lacustrine delta front",
  "lacustrine delta plain",
  "lacustrine deltaic indet.",
  "lacustrine indet.",
  "lacustrine interdistributary bay",
  "lacustrine prodelta",
  "pond",
  "spring",
  
  # Terrestrial
  "channel",
  "floodplain",
  "alluvial fan",
  "channel lag",
  "coarse channel fill",
  "crevasse splay",
  "dry floodplain",
  "dune",
  "eolian indet.",
  "fine channel fill",
  "fissure fill",
  "fluvial-deltaic indet.",
  "fluvial indet.",
  "glacial",
  "interdune",
  "karst indet.",
  "levee",
  "loess",
  "mire/swamp",
  "sinkhole",
  "tar",
  "terrestrial indet.",
  "wet floodplain"
)

#separate the data with non-marine environment from the marine environment
#datasheet with marine environments
marine_env<-dat[!dat$environment%in%omitEnv, ]

#datasheet with non marine environments
non_marine_env <- dat[dat$environment %in% omitEnv,]
################################################################################
#check for taxon environment based on the habitat
#marine
levels(factor(marine_env$taxon_environment))

#remove terrestrial and freshwater taxon environments
omit_tax_env.m <- c("terrestrial",
                    "brackish",
                    "brackish, freshwater",
                    "coastal, freshwater",
                    "coastal, terrestrial",
                    "brackish,freshwater,terrestrial",
                    "freshwater",
                    "freshwater,terrestrial",
                    "")
#kept "" because a lot of taxon_environment entires are blank and the data gets filtered taxonomically later
#keep a datasheet with these taxon environment just for a double check
terr_tax.m <- marine_env[marine_env$taxon_environment %in% omit_tax_env.m,]

#this is the data from the marine dataset which was listed as having terrestrial taxonomic environments
#does it have any entries that are at least exclusively marine
#can only remove exclusively marine for now till order level since from family data is too large

levels(factor(terr_tax.m$order))
mar_ord <- c(
  "Acanthinocyathida",
  "Actiniaria",
  "Actiniscales",
  "Actinodontida",
  "Actinolepidiformes",
  "Actinostromatida",
  "Adapedonta",
  "Aglaspidida",
  "Ajacicyathida",
  "Alcyonacea",
  "Allogastropoda",
  "Ammonitida",
  "Amphipoda",
  "Amphiporida",
  "Ancorinida",
  "Anetshelloida",
  "Anthoathecata",
  "Aplysiida",
  "Archaeocyathida",
  "Archaeogastropoda",
  "Archaeolepadomorpha",
  "Archaeostraca",
  "Arcida",
  "Auloporida",
  "Axinellida",
  "Balanomorpha",
  "Batoidea",
  "Batoidei",
  "Batrachoidiformes",
  "Belodellida",
  "Beloniformes",
  "Belotelsonidea",
  "Beryciformes",
  "Berycomorphi",
  "Brachypoda",
  "Bradoriida",
  "Bradyodontida",
  "Bransonelliformes",
  "Calanticomorpha",
  "Callipodida",
  "Camerothecida",
  "Canadaspidida",
  "Capsulocyathida",
  "Carangiformes",
  "Carcharhiniformes",
  "Cardiida",
  "Carditida",
  "Carybdeida",
  "Cataphracti",
  "Cephalaspidida",
  "Cephalaspidiformes",
  "Cephalodiscida",
  "Ceramiales",
  "Cephalaspidea",
  "Cerithimorpha",
  "Chaetetida",
  "Chancelloriida",
  "Chimaeriformes",
  "Chondrenchelyiformes",
  "Chondrosida",
  "Cladodontomorphii",
  "Cladoselachiformes",
  "Clathrodictyida",
  "Clupeiformes",
  "Cochliodontiformes",
  "Coleoloida",
  "Conocardiida",
  "Conodontophorida",
  "Conulariida",
  "Corallinales",
  "Cornulitida",
  "Coronatae",
  "Coronatida",
  "Craniellida",
  "Cribricyathida",
  "Ctenacanthiformes",
  "Ctenothrissiformes",
  "Cumacea",
  "Cyclida",
  "Cycloneritida",
  "Cyrtodontida",
  "Cyrtonellida",
  "Cyrtoneritida",
  "Dactylopteriformes",
  "Decapoda",
  "Dendrogastrida",
  "Dendroidea",
  "Dentaliida",
  "Dictyoceratida",
  "Diplacanthiformes",
  "Dorsetichthyiformes",
  "Earlandiida",
  "Ebriida",
  "Ebriidea",
  "Echinorhiniformes",
  "Eolepadomorpha",
  "Eunicemorpha",
  "Eunicida",
  "Euphausiacea",
  "Eurypterida",
  "Euthycarcinida",
  "Faretronida",
  "Favositida",
  "Foraminifera",
  "Gadiformes",
  "Gadilida",
  "Gastrochaenida",
  "Gerreiformes",
  "Gigartinales",
  "Gobiiformes",
  "Gonyaulacales",
  "Gorgonacea",
  "Graptoloidea",
  "Gymnosomata",
  "Gyrodontiformes",
  "Halichondrida",
  "Halysitida",
  "Haplosclerida",
  "Heliolitida",
  "Heterocorallia",
  "Heterodontiformes",
  "Heterostropha",
  "Hexanchiformes",
  "Holocentriformes",
  "Hoplostraca",
  "Hupehsuchia",
  "Hybodontiformes",
  "Hydrocorallinae",
  "Hydroida",
  "Ichthyodectiformes",
  "Iniomi",
  "Iniopterygia",
  "Iniopterygiformes",
  "Istiophoriformes",
  "Isopoda",
  "Isospondyli",
  "Isoxyida",
  "Kurtiformes",
  "Labechiida",
  "Lamniformes",
  "Lampridiformes",
  "Lampriformes",
  "Lepetellida",
  "Leptolepidiformes",
  "Leptostraca",
  "Limida",
  "Lithoglyptida",
  "Lithonida",
  "Lituolida",
  "Lophiiformes",
  "Lophogastrida",
  "Lucinida",
  "Lutjaniformes",
  "Lyssakida",
  "Macrosemiiformes",
  "Megalodontida",
  "Menaspiformes",
  "Microconchida",
  "Miliolida",
  "Milleporina",
  "Mimospirida",
  "Modiomorphida",
  "Mollisoniida",
  "Monactinellidae",
  "Monocyathida",
  "Mugiliformes",
  "Myalinida",
  "Myctophiformes",
  "Myida",
  "Myliobatiformes",
  "Mysida",
  "Mytilida",
  "Nassellaria",
  "Neogastropoda",
  "Neomphalida",
  "Nodosariida",
  "Notacanthiformes",
  "Notaspidea",
  "Nuculanida",
  "Nuculida",
  "Ophidiiformes",
  "Ophiopsiformes",
  "Opisthobranchiata",
  "Orectolobiformes",
  "Orodontiformes",
  "Ozarkodinida",
  "Pachastrellida",
  "Pachycormiformes",
  "Palaeocopida",
  "Palaeopantopoda",
  "Paleoloricata",
  "Panderodontida",
  "Pandorida",
  "Pantopoda",
  "Paraconodontida",
  "Parathuramminida",
  "Patellida",
  "Patellogastropoda",
  "Pelecaniformes",
  "Pempheriformes",
  "Pennatuloidea",
  "Perciformes",
  "Perleidiformes",
  "Petalichthyida",
  "Petalodontiformes",
  "Petromyzontiformes",
  "Peyssonneliales",
  "Pharetronida",
  "Phoebodontiformes",
  "Pholadida",
  "Pholadomyida",
  "Pholidophoriformes",
  "Pholidopleuriformes",
  "Phyllodocemorpha",
  "Phyllodocida",
  "Plagiostomi",
  "Plakinida",
  "Platysomiformes",
  "Pleurobranchida",
  "Pleuronectiformes",
  "Pleurotomariida",
  "Podocopida",
  "Poecilosclerida",
  "Polymixiiformes",
  "Polymorphinida",
  "Porata",
  "Porolepidiformes",
  "Poromyida",
  "Priacanthiformes",
  "Prioniodinida",
  "Prioniodontida",
  "Proconodontida",
  "Prohaleciteiformes",
  "Protobranchia",
  "Protocaridida",
  "Protoconodontida",
  "Protomonaxonida",
  "Protopanderodontida",
  "Protospinaciformes",
  "Protremata",
  "Psammodontiformes",
  "Psammosteiformes",
  "Pseudoconodontida",
  "Pterioida",
  "Pteropoda",
  "Ptychodiscales",
  "Ptyctodontida",
  "Ptyctodontiformes",
  "Putapacyathida",
  "Pycnodontiformes",
  "Radiodonta",
  "Rajiformes",
  "Rhabdopleurida",
  "Rhinopristiformes",
  "Rhizodontida",
  "Rhizodontiformes",
  "Rhizostomeae",
  "Robertinida",
  "Rotaliida",
  "Sabellida",
  "Sabelliditida",
  "Sarcinulida",
  "Saurichthyiformes",
  "Scalpelliformes",
  "Scalpellomorpha",
  "Scleroparei",
  "Sclerorhynchiformes",
  "Scombriformes",
  "Scorpaeniformes",
  "Selachii",
  "Semaeostomeae",
  "Septemchitonida",
  "Siphonariida",
  "Siphonophorida",
  "Solemyida",
  "Solenida",
  "Spariformes",
  "Sphaerocoeliida",
  "Sphenocephaliformes",
  "Spionida",
  "Spirillinida",
  "Spirophorida",
  "Spongiomorphida",
  "Spumellaria",
  "Squaliformes",
  "Squalorajiformes",
  "Squatiniformes",
  "Stellispongiida",
  "Stolonifera",
  "Stomatopoda",
  "Stomiiformes",
  "Streptosclerophorida",
  "Stromatoporellida",
  "Stromatoporida",
  "Stylasterina",
  "Styliolinida",
  "Sycettida",
  "Synechodontiformes",
  "Syngnathiformes",
  "Syringostromatida",
  "Tabulaconida",
  "Tanaidacea",
  "Tentaculitida",
  "Terebellida",
  "Terebellomorpha",
  "Tetraodontiformes",
  "Textulariida",
  "Thecosomata",
  "Thelodontiformes",
  "Thoracosphaerales",
  "Thraciida",
  "Thyestiformes",
  "Thyestiida",
  "Tintinnida",
  "Torpediniformes",
  "Tournayellida",
  "Trachypsammiida",
  "Traquairaspidida",
  "Traquairaspidiformes",
  "Tremataspidiformes",
  "Trigoniida",
  "Tryblidiida",
  "Trypanoporida",
  "Tselfatiiformes",
  "Tuarangiida",
  "Tubulariae",
  "Tuzoida",
  "Uranoscopiformes",
  "Vaginulinida",
  "Venerida",
  "Verticillitida",
  "Vetulicolata",
  "Vologdinophyllida",
  "Xandarellida",
  "Xiphosurida",
  "Zeiformes"
)

#these are the exclusively marine orders that exist in the dataset filtered for terrestrial taxon environment
#we remove these taxa from the non marine data 
terr_tax <- terr_tax.m[!terr_tax.m$order %in% mar_ord,]
#this is to be added to the terrestrial dataset later
###############################################################################
terr_tax.m <- terr_tax.m[terr_tax.m$order %in% mar_ord,]
#this dataset now holds exclusively marine order that were previously filtered out
#removing terrestrial taxonomic env from the marine dataset
marine_env <- marine_env[!marine_env$taxon_environment %in% omit_tax_env.m,]
#now add the terr.tax.m to this dataset
marine_env <- rbind(marine_env, terr_tax.m)

#now check if any exclusively terrestrial taxa are in the marine_env dataset
levels(factor(marine_env$phylum))

#remove plants and algae- list first
plants_algae.m <- c(
  "Chlorophyta",
  "Cyanobacteria",
  "Haptophyta",
  "Ochrophyta",
  "Rhodophyta"
)


#removed plants
plants_algae <- marine_env[marine_env$phylum %in% plants_algae.m,]
marine_env <- marine_env[!marine_env$phylum %in% plants_algae.m,]

levels(factor(marine_env$class))

#algal classes
algae <- c(
  "Bacillariophyceae",
  "Bryopsidophyceae",
  "Charophyceae",
  "Chlorophyceae",
  "Chuariophyceae",
  "Coccolithophyceae",
  "Cyanophyceae",
  "Dasycladophyceae",
  "Dinophyceae",
  "Florideophyceae",
  "Hormogoneae",
  "Myxophyceae",
  "Phaeophyceae",
  "Rhodophyceae",
  "Ulvophyceae",
  "Algae"
)

algae_in_marine <- marine_env[marine_env$class %in% algae,]
marine_env <- marine_env[!marine_env$class %in% algae,]
#attach the algae in algae_plant data
plants_algae <- rbind(plants_algae, algae_in_marine)

#remove the non_marine class from marine env
terr_class.m <- c(
  "Branchiopoda",
  "Myriapoda"
)

terr.c.m <- marine_env[marine_env$class %in% terr_class.m,]
#needs to be attached to the terrestrial data later

marine_env <- marine_env[!marine_env$class %in% terr_class.m,]
#otherwise at least to the phylum level we now have a marine dataset

#####now same cleaning for terrestrial######################################

#we already have data filtered for its depositional environments
levels(factor(non_marine_env$taxon_environment))
tax_env.t <- c("terrestrial",
               "brackish",
               "brackish, freshwater",
               "coastal, freshwater",
               "coastal, terrestrial",
               "brackish,freshwater,terrestrial",
               "freshwater",
               "freshwater,terrestrial",
               "")
#"" included simply because a lot of fields in tax_env are empty.
#the data gets filtered taxonomically again
#for now a decision was taken to treat the above environments as non_marine

#terrestrial data having taxon environments that are marine
non_marine_env.m <- non_marine_env[!non_marine_env$taxon_environment %in% tax_env.t,]
levels(factor(non_marine_env.m$family))
#think about changing this to class level

# 1. EXCLUSIVELY MARINE FAMILIES
# Indicators of open ocean, reef, or shelf environments.
Exclusively_Marine <- c(
  "Acanthoceratidae", "Acrotretidae", "Agorophiidae", "Aigialosauridae", "Alcidae", 
  "Ambocoeliidae", "Ambulocetidae", "Amphissitidae", "Amplexidae", "Anazygidae", 
  "Anhangueridae", "Anomiidae", "Arcidae", "Arctostreidae", "Arietitidae", 
  "Armenoceratidae", "Aspidorhynchidae", "Astartidae", "Asterigerinidae", "Asteroceratidae", 
  "Athyrididae", "Aulophyllidae", "Aviculopectinidae", "Baculitidae", "Bairdiidae", 
  "Bakevelliidae", "Balaenidae", "Balaenopteridae", "Baptornithidae", "Basilosauridae", 
  "Belemnitellidae", "Belemnitidae", "Bellerophontidae", "Bolivinidae", "Brachycytheridae", 
  "Brodavidae", "Buchiidae", "Calcarinidae", "Callodictyonidae", "Camarotoechiidae", 
  "Camerospongiidae", "Cancellothyrididae", "Cassidulidae", "Cassidulinidae", "Celleporidae", 
  "Ceratolithaceae", "Cetotheriidae", "Chabakoviacea", "Chenendoporidae", "Chionidae", 
  "Chitonidae", "Chonetidae", "Cidaridae", "Cladophylliidae", "Clypeasteridae", 
  "Clypeidae", "Cocconeidaceae", "Codiaceae", "Coeloceratidae", "Collignoniceratidae", 
  "Conulidae", "Coronodonidae", "Craniidae", "Crassatellidae", "Craticulariidae", 
  "Crioceratitidae", "Cryptoclididae", "Cupuladriidae", "Cyamodontidae", "Cyathaxoniidae", 
  "Cyathopsidae", "Cycloconchidae", "Cylindroleberididae", "Cylindrophymatidae", "Cymatosauridae", 
  "Cymbospondylidae", "Cyrtinidae", "Cystodictyonidae", "Cystoseiraceae", "Dactylioceratidae", 
  "Dalmanellidae", "Dasycladaceae", "Delphinidae", "Dermochelyidae", "Dermochelyoidae", 
  "Desmatophocidae", "Desmoceratidae", "Dielasmatidae", "Dimorphoceratidae", "Diomedeidae", 
  "Discinidae", "Discoididae", "Discospirinidae", "Dokimokephalidae", "Dugongidae", 
  "Echinidae", "Elasmosauridae", "Elkaniidae", "Elythidae", "Entoliidae", 
  "Eoconulidae", "Eoderoceratidae", "Eotomariidae", "Epistomariidae", "Eschrichtiidae", 
  "Euclastidae", "Euphylliidae", "Eurhinodelphinidae", "Faviidae", "Fenestellidae", 
  "Fibulariidae", "Flemingostreidae", "Flustridae", "Ganopristodidae", "Garwoodiaceae", 
  "Gastrioceratidae", "Gibbithyrididae", "Girvanellaceae", "Glycymerididae", "Goniasteridae", 
  "Gosseletinidae", "Gryphaeidae", "Halobiidae", "Hapsiphyllidae", "Healdiidae", 
  "Hedbergellidae", "Hemiasteridae", "Hemigordiopsidae", "Hesperornithidae", "Heterohelicidae", 
  "Hildoceratidae", "Holasteridae", "Holocrinidae", "Hunanopectinidae", "Hydrobatidae", 
  "Hyposaleniidae", "Ichthyosauridae", "Induszalimidae", "Kentriodontidae", "Laridae", 
  "Leperditiidae", "Lepraliellidae", "Leptocleididae", "Linoproductidae", "Loboidothyrididae", 
  "Loveniidae", "Loxonematidae", "Lunulitidae", "Malleidae", "Manzanellidae", 
  "Marjumiidae", "Megaphyllitidae", "Metriorhynchidae", "Mimodactylidae", "Modiomorphidae", 
  "Monodontidae", "Montlivaltiidae", "Mucrospiriferidae", "Muensteroceratidae", "Murchisoniidae", 
  "Naticopsidae", "Nautilidae", "Neitheidae", "Neocomitidae", "Nothosauridae", 
  "Nuculidae", "Oceanitidae", "Oculinidae", "Odobenidae", "Olcostephanidae", 
  "Ophiuridae", "Ophthalmosauridae", "Oreasteridae", "Ornithocheiridae", "Orthoceratoidea", 
  "Orthotetidae", "Ostreidae", "Otariidae", "Otoitidae", "Oxytomidae", 
  "Pachydiscidae", "Pachypleurosauridae", "Paleoparadoxiidae", "Paracypridinae", "Paragastrioceratidae", 
  "Patellidae", "Pectinidae", "Pelagornithidae", "Pentacrinitidae", "Petalaxidae", 
  "Phidoloporidae", "Phillipsiidae", "Phocadae", "Phocidae", "Phocoenidae", 
  "Phymatoceratidae", "Physeteridae", "Pinnidae", "Placenticeratidae", "Placochelyidae", 
  "Placodontidae", "Plaesiomyidae", "Platyceratidae", "Plesiosauridae", "Plicatulidae", 
  "Pliosauridae", "Polycotylidae", "Polyptychitidae", "Poritidae", "Posidoniidae", 
  "Productidae", "Propeamussiidae", "Prospondylidae", "Protostegidae", "Prymnesiophycidae", 
  "Pseudozygopleuridae", "Pteranodontidae", "Pteriidae", "Pterineidae", "Pterinopectinidae", 
  "Pterocephaliidae", "Ptychopariidae", "Punctospiriferidae", "Ranellidae", "Remingtonocetidae", 
  "Reticulariidae", "Rhipidomellidae", "Rhomaleosauridae", "Rhomboporidae", "Rhynchonellidae", 
  "Rhynchoporidae", "Rhynchotrematidae", "Rotaliidae", "Scaphitidae", "Schizasteridae", 
  "Schizophoriidae", "Schloenbachiidae", "Sentosiidae", "Sepiidae", "Septoporidae", 
  "Solemyidae", "Soleniscidae", "Sowerbyellidae", "Spheniscidae", "Sphenodiscidae", 
  "Spiriferidae", "Spiriferinidae", "Spondylidae", "Squalodelphinidae", "Stephanoceratidae", 
  "Sternoptychidae", "Strongylocentrotidae", "Subulitidae", "Teleosauridae", "Terebrataliidae", 
  "Terebratulidae", "Tetragonitidae", "Toxasteridae", "Toxochelyidae", "Toxopneustidae", 
  "Trigoniidae", "Triploporellaceae", "Tropitidae", "Tryplasmatidae", "Turrilitidae", 
  "Uraliniidae", "Uvigerinidae", "Ventriculitidae", "Zaphrentoididae", "Ziphiidae", 
  "Zygopleuridae", "NO_FAMILY_SPECIFIED"
)

# 2. EXCLUSIVELY NON-MARINE FAMILIES
# Indicators of freshwater lakes, rivers, or terrestrial settings.
Exclusively_Non_Marine <- c(
  "Aegyptosuchidae", "Allodaposuchidae", "Antronestheriidae", "Anurognathidae", "Atoposauridae", 
  "Aulacoseiraceae", "Azhdarchidae", "Baurusuchidae", "Bernissartiidae", "Candidodontidae", 
  "Candonidae", "Carbonitidae", "Ceratodontidae", "Chaoyangopteridae", "Chirodipteridae", 
  "Chlorococcaceae", "Chroococcaceae", "Cimolopterygidae", "Cladornithidae", "Conchopomatidae", 
  "Ctenodontidae", "Cyclocyprididae", "Cyprididae", "Cytherissinellidae", "Cyzicidae", 
  "Dakotornithidae", "Daphniidae", "Darwinulidae", "Dipteridae", "Dortokidae", 
  "Dsungaripteridae", "Eosestheriidae", "Estheriellidae", "Euestheriidae", "Eunotiaceae", 
  "Fleurantiidae", "Fushunograptiidae", "Gnathorhizidae", "Goniopholididae", "Hydrodictyaceae", 
  "Hylaeochampsidae", "Ilyocyprididae", "Iniidae", "Itasuchidae", "Jacanidae", 
  "Leaiidae", "Limnadiidae", "Limnadopsidae", "Lioestheriidae", "Lipotidae", 
  "Lymnocytheridae", "Mahajangasuchidae", "Neoceratodontidae", "Notodromadidae", "Osteolepidae", 
  "Paralligatoridae", "Pedionomidae", "Peirosauridae", "Phaneropleuridae", "Pinnulariaceae", 
  "Planocraniidae", "Platanistidae", "Pluvianidae", "Polygraptidae", "Powichthyidae", 
  "Prasuchonellidae", "Protopteridae", "Ptychoceratodontidae", "Raeticodactylidae", "Rhegminornithidae", 
  "Rhynchodipteridae", "Rivulariaceae", "Rostratulidae", "Sagenodontidae", "Saraikisauridae", 
  "Scaphognathidae", "Scenedesmaceae", "Shipingiidae", "Sinusuellidae", "Sphagesauridae", 
  "Stomatosuchidae", "Stromerosuchidae", "Sulaimanisuchidae", "Tapejaridae", "Thinocoridae", 
  "Triopsidae", "Turnicidae", "Uruguaysuchidae", "Wukongopteridae", "Youngolepididae"
)

# 3. EURYHALINE / MIXED / MARGINAL FAMILIES
# Taxa found in both, brackish water specialists, or families with high uncertainty.
#Euryhaline_Mixed <- c(
 # "Achnanthaceae", "Acipenseridae", "Agorophiidae", "Alligatoridae", "Ariidae", 
  #"Assimineidae", "Bacillariaceae", "Boreopteridae", "Burhinidae", "Campylognathoididae", 
  #"Cardiidae", "Cardiniidae", "Carditidae", "Catenulaceae", "Cavidae", 
  #"Charadriidae", "Cheloniidae", "Chirodipteridae", "Chionidae", "Crocodylidae", 
  #"Ctenochasmatidae", "Cylindroleberididae", "Cytheridae", "Cytherideidae", "Dimorphodontidae", 
  #"Diploneidaceae", "Dyrosauridae", "Fragilariaceae", "Gallodactylidae", "Gavialidae", 
  #"Glareolidae", "Gomphonemataceae", "Haematopodidae", "Hemidiscaceae", "Henodontidae", 
  #"Istiodactylidae", "Lingulidae", "Lonchodectidae", "Mastogloiaceae", "Melosiraceae", 
  #"Mesosauridae", "Mustelidae", "Naviculaceae", "Pandiomedeidae", 
  #"Pelecanidae", "Pholidosauridae", "Platysomidae", "Plotosidae", "Productellidae", 
  #"Progonocytheridae", "Protoplotidae", "Pteraichnidae", "Recurvirostridae", "Rhamphorhynchidae", 
  #"Rhopalodiaceae", "Scolopacidae", "Stauroneidaceae", "Stercorariidae", "Surirellaceae", 
  #"Tabellariaceae", "Thalassionemataceae", "Thalassiosiraceae", "Trapezoidellidae", "Volganellidae"
#)
#don't know what should be done with the euryhaline taxon yet- consult

#dataset for family level taxon in non_marine_env.m that is actually non marine 
non_marine_env.t <- non_marine_env.m[non_marine_env.m$family %in% Exclusively_Non_Marine,]
#add to terrestrial 

#dataset for family level taxon in non_marine_env.m that are exclusively marine
non_marine_env.m <- non_marine_env.m[non_marine_env.m$family %in% Exclusively_Marine,]

#these can now be added to the marine dataset (marine_env)
marine_env <- rbind(marine_env, non_marine_env.m)
#sanity check at least till phylum to check if non marine are not there
levels(factor(marine_env$phylum))
#for now seem all marine just check for the velvet worms since i read some fossil
#ones were actually marine and then consider removing all algae
##################################################################
#final terrestrial filtering
#only include taxa that has taxon environment as non marine
non_marine_env <- non_marine_env[non_marine_env$taxon_environment %in% tax_env.t,]

#another sanity check
#can only do at Order level since family data becomes too large
levels(factor(non_marine_env$order))
Exclusively_Marine_Orders <- c(
  # --- Extinct Marine Fish & Cartilaginous Fish ---
  "Chimaeriformes", "Cochliodontiformes", "Ctenacanthiformes", "Echinorhiniformes", 
  "Eugeneodontiformes", "Helodontiformes", "Heterodontiformes", "Hexanchiformes", 
  "Hybodontiformes", "Ichthyodectiformes", "Ichthyotomi", "Ischnacanthiformes", 
  "Lamniformes", "Onychodontiformes", "Orectolobiformes", "Orodontiformes", 
  "Pachycormiformes", "Petalodontiformes", "Phoebodontiformes", "Pristiophoriformes", 
  "Protacrodontiformes", "Ptyctodontida", "Ptyctodontiformes", "Pycnodontiformes", 
  "Squaliformes", "Squatiniformes", "Symmoriiformes", "Synechodontiformes", 
  "Xenacanthida", "Xenacanthiformes", "Tselfatiiformes",
  
  # --- Marine Pelagic & Deep-Sea Bony Fish ---
  "Acanthuriformes", "Acropomatiformes", "Alepisauriformes", "Aulopiformes", 
  "Beryciformes", "Caproiformes", "Crossognathiformes", "Holocentriformes", 
  "Istiophoriformes", "Myctophiformes", "Scombriformes", "Stomiiformes", 
  "Trachichthyiformes", "Zeiformes",
  
  # --- Marine Invertebrates (Stenohaline) ---
  "Auloporida", "Ceramiales", "Chaetetida", "Corallinales", "Dictyoceratida", 
  "Dictyopteridiales", "Eurypterida", "Favositida", "Graptoloidea", "Hapalidiales", 
  "Nassellaria", "Ozarkodinida", "Panderodontida", "Pennatulacea", "Pholadida", 
  "Pholadomyida", "Pleurotomariida", "Pollicipomorpha", "Scalpellomorpha", 
  "Tentaculitida", "Thecosomata", "Trigoniida",
  
  # --- Ancient Marine Agnathans (Shell-skinned fish) ---
  "Benneviaspidida", "Benneviaspidiformes", "Cyathaspidiformes", "Eugaleaspidiformes", 
  "Huananaspidiformes", "Lepidaspidiformes", "Loganelliiformes", "Pteraspidiformes", 
  "Tesseraspidiformes", "Thelodontiformes", "Thyestiformes", "Thyestiida", 
  "Traquairaspidiformes", "Zenaspidida", "Zhaotongaspidiformes"
)

#marine taxa in terrestrial dataset after removing the taxon env having marine settings
terr_tax.mm <- non_marine_env[non_marine_env$order %in% Exclusively_Marine_Orders,]
#These will again be added to marine

#remove the above orders from the non marine environments
non_marine_env <- non_marine_env[!non_marine_env$order %in% Exclusively_Marine_Orders,]

#bind the marine taxa to marine
marine_env <- rbind(marine_env, terr_tax.mm)

#terrestrial

non_marine_env <- rbind(terr_tax, non_marine_env)
non_marine_env <- rbind(non_marine_env.t, non_marine_env)
non_marine_env <- rbind(terr.c.m, non_marine_env)

#check for plants in non_marine 
levels(factor(non_marine_env$phylum))

plants <- c(
  "Aneurophytophyta",
  "Angiospermae",
  "Anthocerophyta",
  "Bryophyta",
  "Charophyta",
  "Cladoxylophyta",
  "Coniferophyta",
  "Cycadeoideophyta",
  "Cycadophyta",
  "Embryophyta",
  "Equisetophyta",
  "Filicophyta",
  "Ginkgophyta",
  "Gnetophyta",
  "Gymnospermae",
  "Isoetophyta",
  "Lycophyta",
  "Lycopodiophyta",
  "Lycopodophyta",
  "Magnoliophyta",
  "Marchantiophyta",
  "Peltaspermophyta",
  "Progymnospermophyta",
  "Psilophytophyta",
  "Pteridophyta",
  "Pteridospermophyta",
  "Spermatophyta",
  "Sphenophyta",
  "Tracheophyta",
  "Zosterophyllophyta"
)

algae.t <- c(
  "Charophyta",
  "Chlorophyta",
  "Cyanobacteria",
  "Dinomastigota",
  "Dinozoa",
  "Ochrophyta",
  "Rhodophyta"
)

plants.t <- non_marine_env[non_marine_env$phylum %in% plants,]
non_marine_env <- non_marine_env[!non_marine_env$phylum %in% plants,] 
#remove algae
algae.tt <- non_marine_env [non_marine_env$phylum %in% algae.t,]
non_marine_env <- non_marine_env[!non_marine_env$phylum %in% algae.t,]

#rbind
plants_algae <- rbind(plants.t, plants_algae)
plants_algae <- rbind(algae.tt, plants_algae)

#marine phyla in non marine
exclusively_marine.tt <- c(
  "Chaetognatha",
  "Ctenophora",
  "Kinorhyncha",
  "Pogonophora",
  "Radiozoa",
  "Sipuncula"
)

marine.tt <- non_marine_env[non_marine_env$phylum %in% exclusively_marine.tt,]
non_marine_env <- non_marine_env[!non_marine_env$phylum %in% exclusively_marine.tt,]
#rbind
marine_env <- rbind(marine.tt, marine_env)
################################################################################

################################################################################
#more filtering

#marine
marine_env <- subset(marine_env, accepted_rank!="")
marine_env <- subset(marine_env, genus!="") # consider to also allow family-level ids

#think if you need to remove amphibious data
#consider removing reef data

#non marine
non_marine_env <- subset(non_marine_env, accepted_rank!="")
non_marine_env <- subset(non_marine_env, genus!="") # consider to also allow family-level ids

#plants algae
plants_algae <- subset(plants_algae, accepted_rank != "")
plants_algae <- subset(plants_algae, genus != "")

#final filter at phylum level
#non marine
#marine in non_marine
levels(factor(non_marine_env$phylum))
marine_in_nonmarine <- c("Hemichordata", "Priapulida", "Scalidophora", "Placozoa",
                         "Petalonamae", "Proarticulata")
final_add_marine <- non_marine_env[non_marine_env$phylum %in% marine_in_nonmarine,]
non_marine_env<- non_marine_env[!non_marine_env$phylum %in% marine_in_nonmarine,]
marine_env <- rbind(final_add_marine, marine_env)
#algae in non marine
algae_in_non_marine <- c("Ascomycota", "Basidiomycota", "Chytridiomycota",
                         "Oomycota")
final_add_algae <- non_marine_env[non_marine_env$phylum %in% algae_in_non_marine,]
non_marine_env <- non_marine_env[!non_marine_env$phylum %in% algae_in_non_marine,]
plants_algae <- rbind(final_add_algae, plants_algae)

#marine
#non marine in marine
levels(factor(marine_env$phylum))

#only plants and algae in the list
final_add_plant_algae <- c("Peltaspermophyta","Chlorophyta", "Rhodophyta",
                           "Ochrophyta", "Haptophyta", "Dinozoa", "Cyanobacteria")
plant_algae.mm <- marine_env[marine_env$phylum %in% final_add_plant_algae,]
marine_env <- marine_env[!marine_env$phylum %in% final_add_plant_algae,]
plants_algae <- rbind(plant_algae.mm, plants_algae)

#plant_algae
levels(factor(plants_algae$phylum))
#no metazoans present in the list. We are OK for now to proceed
#write.csv(marine_env, file = "data/marine_occurrences.csv", row.names = F)
#write.csv(non_marine_env, file = "data/non_marine_occurrences.csv", row.names = F)
#write.csv(terr_plant, file = "data/terrestrial_plants.csv", row.names = F)
#the marine dataset is 4 to 5 times larger
#Now you can save these files

#barplot(table(non_marine_env$environment))
#non_marine_env[non_marine_env$environment == "marine indet.",]
#barplot(table(marine_env$environment))
