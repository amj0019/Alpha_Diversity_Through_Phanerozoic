#Filtering out the terrestrial dataset into different clades
#Converting it to abundance data
#set the working directory
setwd("C:\Users\amjos\OneDrive\Desktop\Phanerozoic_Alpha_Diversity")

#load in the data
non_marine <- read.csv("data/non_marine_occ.csv")
plants_algae <- read.csv("data/plant_algae_occ.csv")

#get the list at order level
#it would be ideal to directly filter at the genus or family level, but the data is too large
no_order <- non_marine[which(non_marine$order == "NO_ORDER_SPECIFIED"),]
non_marine <- non_marine[which(non_marine$order != "NO_ORDER_SPECIFIED"),]

levels(factor(non_marine$order))
################################################################################
#group these orders
#do the non marine first and then plants later
# 1. Non-marine / Terrestrial Tetrapods
# (Amphibians, non-marine reptiles, synapsids, non-marine mammals, birds, and terrestrial trace fossils)
non_marine_terrestrial_tetrapods_order <- c(
  "Accipitriformes", "Acreodi", "Adelospondyli", "Aepyornithiformes", "Aistopoda", 
  "Alexornithiformes", "Anagalida", "Anomodontia", "Anseriformes", "Anthracosauromorpha", 
  "Anura", "Apodiformes", "Apterygiformes", "Araeoscelidia", "Araeosceloidea", 
  "Artiodactyla", "Astrapotheria", "Avetheropoda", "Balaenicipitiformes", "Bucerotiformes", 
  "Caprimulgiformes", "Captorhinomorpha", "Cariamiformes", "Carnivora", "Carnivoripedida", 
  "Casuariiformes", "Cathartiformes", "Cathayornithiformes", "Caudata", "Choristodera", 
  "Ciconiiformes", "Cimolesta", "Cingulata", "Coliiformes", "Columbiformes", 
  "Condylarthra", "Confuciusornithiformes", "Coraciiformes", "Cotylosauria", "Creodonta", 
  "Crocodylia", "Cuculiformes", "Dasyuromorphia", "Deltatheroida", "Dermoptera", 
  "Diatrymiformes", "Dicynodontia", "Didelphimorphia", "Didymoconida", "Dinocerata", 
  "Dinornithiformes", "Dipodichnites", "Diprotodontia", "Docodonta", "Dromornithiformes", 
  "Dryolestida", "Embrithopoda", "Eoenantiornithiformes", "Eosuchia", "Eupantotheria", 
  "Eurypygiformes", "Eutriconodonta", "Falconiformes", "Galbuliformes", "Galliformes", 
  "Gastornithiformes", "Glires", "Gruiformes", "Gymnophiona", "Hyaenodonta", 
  "Hyracoidea", "Jeholornithiformes", "Kannemeyeriiformes", "Lagomorpha", "Leptosomiformes", 
  "Lysorophia", "Macroscelidea", "Marsupialia", "Meridiolestida", "Mesitornithiformes", 
  "Microbiotheria", "Microsauria", "Mixodontia", "Monotremata", "Morganucodonta", 
  "Multituberculata", "Mystiornithiformes", "Notoryctemorphia", "Notoungulata", "Omnivoropterygiformes", 
  "Opisthocomiformes", "Ornithischipedida", "Otidiformes", "Palaeosomatida", "Panameriungulata", 
  "Pantotheria", "Pareiasaurida", "Passeriformes", "Paucituberculata", "Pelecaniformes", 
  "Pelycosauria", "Peramelemorphia", "Peramura", "Perissodactipedida", "Perissodactyla", 
  "Phaethontiformes", "Phoenicopteriformes", "Pholidota", "Piciformes", "Podargiformes", 
  "Podicipediformes", "Praeornithiformes", "Primates", "Proboscidea", "Procreodi", 
  "Proteida", "Proteutheria", "Protorosauria", "Pseudoscorpiones", "Psittaciformes", 
  "Pterocliformes", "Pterosauria", "Ptolemaiida", "Ralliformes", "Rheiformes", 
  "Rhynchocephalia", "Rhynchosauria", "Rodentia", "Salientia", "Sandcoleiformes", 
  "Sauria", "Saurischipedida", "Scandentia", "Shuotheridia", "Sparassodonta", 
  "Sphenodontia", "Squamata", "Strigiformes", "Struthioniformes", "Suliformes", 
  "Symmetrodonta", "Temnospondyli", "Testudines", "Thecodontia", "Theriodontia", 
  "Therocephalia", "Theromorpha", "Tinamiformes", "Trilophosauria", "Trogoniformes", 
  "Tubulidentata", "Urodela", "Xenarthra", "Xenungulata", "Yalkaparidontia", 
  "Yandangithiformes", "Yanornithiformes"
)

# 2. Non-marine Arthropods
# (Insects, terrestrial & freshwater arachnids, myriapods, non-marine hexapods, and freshwater/fossil branchiopods)
non_marine_arthropods_order <- c(
  "Acariformes", "Alienoptera", "Amblypygi", "Amynilyspedida", "Apatohymenoptera", 
  "Apochela", "Araneae", "Araneida", "Archaeognatha", "Archidesmida", 
  "Arthropleurida", "Blattaria", "Blattodea", "Callipodida", "Caloneurodea", 
  "Campylopterodea", "Carbotriplurida", "Cephalobaenida", "Chordeumatida", "Cnemidolestodea", 
  "Coleoptera", "Colpomyida", "Cowiedesmida", "Coxoplectoptera", "Dermaptera", 
  "Devonobiomorpha", "Diaphanopterodea", "Diplostraca", "Diplura", "Diptera", 
  "Embioptera", "Entomobryomorpha", "Eoblattida", "Eocoronoptera", "Ephemeroptera", 
  "Eugeroptera", "Euphoberiida", "Geophilomorpha", "Geroptera", "Glomerida", 
  "Glomeridesmida", "Glosselytrodea", "Grylloblattodea", "Haptopoda", "Hemiptera", 
  "Hymenoptera", "Hypoperlida", "Julida", "Kukaloptera", "Lepidoptera", 
  "Lithobiomorpha", "Mantodea", "Mantophasmatodea", "Mecoptera", "Megaloptera", 
  "Meganisoptera", "Megasecoptera", "Miomoptera", "Mixotermitoidea", "Necrotrichoptera", 
  "Neuroptera", "Notoptera", "Notostraca", "Odonata", "Opiliones", 
  "Orthoptera", "Palaeocaridacea", "Palaeodictyoptera", "Palpigradi", "Paoliida", 
  "Parachela", "Parasitiformes", "Permopsocida", "Permothemistida", "Permotrichoptera", 
  "Phalangiotarbida", "Phasmatodea", "Platydesmida", "Plecoptera", "Pleurojulida", 
  "Poduromorpha", "Polydesmida", "Polyxenida", "Polyzoniida", "Protelytroptera", 
  "Protoneuroptera", "Protorthoptera", "Psocodea", "Raphidioptera", "Reculida", 
  "Ricinulei", "Schizomida", "Scolopendrellida", "Scolopendromorpha", "Scorpiones", 
  "Scutigeromorpha", "Siphonaptera", "Siphoniulida", "Siphonophorida", "Skleroptera", 
  "Solifugae", "Spirobolida", "Spirostreptida", "Stemmiulida", "Strepsiptera", 
  "Symphypleona", "Tarachoptera", "Tetramerocerata", "Thelyphonida", "Thysanoptera", 
  "Trichoptera", "Trigonotarbida", "Uraraneida", "Zoraptera", "Zosterogrammida", 
  "Zygentoma"
)

# 3. Freshwater Dwelling
# (Exclusively/predominantly freshwater fishes, bivalves, rotifers, freshwater micro-fauna/sponges)
freshwater_dwelling_order <- c(
  "Aeduelliformes", "Amiiformes", "Anabantiformes", "Ceratodontiformes", "Characiformes", 
  "Cichliformes", "Ctenodontiformes", "Cypriniformes", "Cyprinodontiformes", "Dapediiformes", 
  "Dipteriformes", "Elonichthyiformes", "Esociformes", "Galaxiiformes", "Haplotaxida", 
  "Hiodontiformes", "Lepisosteiformes", "Lycopteriformes", "Monogonata", "Osteoglossiformes", 
  "Paramblypteriformes", "Percopsiformes", "Philodinida", "Pholidophoriformes", "Pholidopleuriformes", 
  "Polypteriformes", "Ptycholepidiformes", "Redfieldiiformes", "Rhizodontida", "Rhizodontiformes", 
  "Salmoniformes", "Semionotiformes", "Siluriformes", "Sphaeriida", "Spongillida", 
  "Tarrasiiformes", "Unionida", "Xenacanthida", "Xenacanthiformes"
)

# 4. Other Non-Marine
# (Terrestrial/subaerial molluscs, velvet worms, terrestrial/parasitic nematodes, fungi, and land liverworts/amoebae)
other_non_marine_order <- c(
  "Arcellinida", "Architaenioglossa", "Archonychophora", "Desmoscolecida", "Ellobiida", 
  "Euonychophora", "Hepaticopsida", "Hyphomycetes", "Melanconiales", "Mermithida", 
  "Moniliales", "Oxyurida", "Rhabditida", "Sphaeropsidales", "Stylommatophora"
)

# 5. Marine
# (Marine fishes, agnathans, placoderms, sharks/rays, marine tetrapods/cetaceans, marine invertebrates, microfossils, algae)
marine_order <- c(
  "Acanthodiformes", "Acanthothoraci", "Acanthuriformes", "Acipenseriformes", "Acropomatiformes", 
  "Actinodontida", "Actinolepidiformes", "Adapedonta", "Aeschronectida", "Agnostida", 
  "Albuliformes", "Alepocephaliformes", "Amphiaspidiformes", "Amphicentriformes", "Amphipoda", 
  "Anabaritida", "Anacanthini", "Anachronistiformes", "Anaspidiformes", "Anguilliformes", 
  "Antarctilamniformes", "Antiarchi", "Apholiformes", "Araripchthyiformes", "Archaediscida", 
  "Archaeogastropoda", "Archaeostraca", "Archinacellida", "Archipelepidiformes", "Arcida", 
  "Argentiniformes", "Argentinoptera", "Arthrodira", "Arthrothoraci", "Asarotiformes", 
  "Ascalaboidiformes", "Aspiculata", "Asterolepidiformes", "Astrapidiformes", "Astraspidiformes", 
  "Atheriniformes", "Aulopiformes", "Balanomorpha", "Basommatophora", "Batoidea", 
  "Batrachoidiformes", "Beloniformes", "Benneviaspidida", "Benneviaspidiformes", "Birkeniida", 
  "Birkeniiformes", "Blenniiformes", "Bothriolepidiformes", "Bransonelliformes", "Brindabellaspida", 
  "Calyptoptomatida", "Caproiformes", "Carangiformes", "Carcharhiniformes", "Cardiida", 
  "Cardiolariatida", "Carditida", "Centrarchiformes", "Cephalaspida", "Cephalaspidea", 
  "Cephalaspidiformes", "Cerithimorpha", "Cetacea", "Charadriiformes", "Chasmataspidida", 
  "Cheloniellida", "Chiroptera", "Clavulina", "Climatiiformes", "Clupeiformes", 
  "Coelacanthiformes", "Colymbiformes", "Concavicarida", "Conchyliocarida", "Conulariida", 
  "Conularina", "Copodontiformes", "Corvaspidiformes", "Crossognathiformes", "Cryptodontia", 
  "Cyathaspidiformes", "Cyclida", "Cycloneritida", "Debeeriiformes", "Decapoda", 
  "Dentaliida", "Dialipiniformes", "Diplacanthiformes", "Elegestolepidida", "Ellimmichthyiformes", 
  "Elopiformes", "Enantiopoda", "Endeiolepidiformes", "Endothyrida", "Enoplida", 
  "Eocarida", "Eocaridacea", "Ephippiformes", "Eugaleaspidiformes", "Eugeneodontiformes", 
  "Euomphalina", "Euphausiacea", "Eurynotoidiformes", "Euthycarcinida", "Foraminifera", 
  "Fortiforcipida", "Furcacaudiformes", "Fuxianhuiida", "Gadiformes", "Galeommatida", 
  "Gaviiformes", "Gerreiformes", "Gobiiformes", "Gonorynchiformes", "Gyrodontiformes", 
  "Habeliida", "Hanyangaspidiformes", "Helmetiida", "Helodontiformes", "Hemicaridea", 
  "Heterognathi", "Heterosomata", "Heterostropha", "Heterostrophia", "Huananaspidiformes", 
  "Hymenocarina", "Hymenostraca", "Hyolithelminthida", "Ionoscopiformes", "Ischnacanthida", 
  "Ischnacanthiformes", "Isopoda", "Jamoytiiformes", "Jugulares", "Kazachstanicyathida", 
  "Khmeriamorpha", "Kilbuchophyllida", "Kinetoplastida", "Kiringellida", "Kurtiformes", 
  "Kyphosichthyiformes", "Labriformes", "Leanchoiliida", "Lemniscaterina", "Lepetellida", 
  "Lepidaspidiformes", "Lepidocoleomorpha", "Leptolepidiformes", "Lichenariida", "Limida", 
  "Limnomedusae", "Lituolida", "Loftusiida", "Loganelliiformes", "Lophiiformes", 
  "Lophogastrida", "Louwoichthyiformes", "Lucinida", "Luganoiiformes", "Luolishaniida", 
  "Lutjaniformes", "Macropetalichthyiformes", "Macrosemiiformes", "Marrellida", "Megalopiformes", 
  "Miliolida", "Miskoiida", "Mongolepidida", "Mugiliformes", "Myalinida", 
  "Myliobatiformes", "Myllokunmingiiformes", "Mytilida", "Myxiniformes", "Neogastropoda", 
  "Neotaenioglossa", "Neritoina", "Nodosariida", "Nowakiida", "Nuculanida", 
  "Odaraiida", "Omalodontiformes", "Onychodontiformes", "Ophidiiformes", "Ophiopsiformes", 
  "Osmeriformes", "Osteolepidiformes", "Osteolepiformes", "Palaeocopida", "Palaeonisciformes", 
  "Palaeostomatopoda", "Paleonisciformes", "Pandorida", "Panxianichthyiformes", "Paphosisciformes", 
  "Parasemionotiformes", "Peltopleuriformes", "Pennatuloidea", "Perciformes", "Perleidiformes", 
  "Petalichthyida", "Petromyzontiformes", "Phlebolepidiformes", "Phlyctaeniiformes", "Phosphatocopida", 
  "Phyllodocemorpha", "Phytomastigophora", "Placopleuriformes", "Platysomiformes", "Plectida", 
  "Pleuronectiformes", "Podocopida", "Pollicipomorpha", "Polybranchiaspidiformes", "Polymerolepidiformes", 
  "Porolepidiformes", "Poromyida", "Priacanthiformes", "Pristiophoriformes", "Procorniculinida", 
  "Prosamatifera", "Protacrodontiformes", "Protomonaxonida", "Protopanderodontida", "Psammosteiformes", 
  "Pseudopetalichthyiformes", "Pteraspidiformes", "Pulchrilaminida", "Radiofibrosclerida", "Rajiformes", 
  "Rangeomorpha", "Rhenanida", "Rhinopristiformes", "Ribeirioida", "Robertinida", 
  "Rotaliida", "Sabellida", "Sachitida", "Sandiviiformes", "Saurichthyiformes", 
  "Scanilepidiformes", "Sclerorhynchiformes", "Scorpaeniformes", "Sedentarida", "Shieliiformes", 
  "Sigmatosclerophorida", "Sinacanthida", "Sinolepiformes", "Sirenia", "Solemyida", 
  "Sorbeoconcha", "Spariformes", "Spiomorpha", "Squatinactiformes", "Stensioelliformes", 
  "Stomatopoda", "Strabopida", "Stylephoriformes", "Symmoriiformes", "Syngnathiformes", 
  "Tanaidacea", "Tesseraspidiformes", "Tetraodontiformes", "Thraciida", "Tianzhushanelliformes", 
  "Torpediniformes", "Trachichthyiformes", "Turrilepadomorpha", "Umbraculomorpha", "Uranoscopiformes", 
  "Vaginulinida", "Vendotaeniales", "Venerida", "Verrucomorpha", "Volynitida", 
  "Waptiida", "Xenusiida", "Xiphosurida", "Yohoiida", "Yunnanolepidiformes", 
  "Zhaotongaspidiformes"
)
################################################################################
#create new datasets
#the order classification are already different than the class classifications
#just check why this is happening
#currently there is no other way of dealing with this
#terrestrial tetrapods
terrestrial_tetrapods <- non_marine[non_marine$order %in% non_marine_terrestrial_tetrapods_order,]

#terrestrial arthropods
terrestrial_arthropods <- non_marine[non_marine$order %in% non_marine_arthropods_order,]

#freshwater dwelling
freshwater_orders <- non_marine[non_marine$order %in% freshwater_dwelling_order,]

#other non marine (bivalves, gastropods)
other_non_marine <- non_marine[non_marine$order %in% other_non_marine_order,]

#marine occurrences
marine_in_non_marine <- non_marine[non_marine$order %in% marine_order,]

################################################################################
#filter from the no order group
levels(factor(no_order$family))
no_family <- no_order[which(no_order$family == "NO_FAMILY_SPECIFIED"),]
no_order <- no_order[which(no_order$family != "NO_FAMILY_SPECIFIED"),]

# 1. Non-marine / Terrestrial Tetrapods
# (Amphibians, non-marine reptiles, dinosaurs, pterosaurs, birds, mammals, and terrestrial tracks/eggs)
non_marine_terrestrial_tetrapods_family <- c(
  "Abelisauridae", "Acanthostegidae", "Acherontiscidae", "Acleistorhinidae", "Adalatheriidae", 
  "Adapisoriculidae", "Aegyptosuchidae", "Allodaposuchidae", "Allosauridae", "Alphadontidae", 
  "Alvarezsauridae", "Ameghinichnidae", "Amphilestidae", "Amphitheriidae", "Anatoliadelphyidae", 
  "Anchisauridae", "Anchisauripodidae", "Ankylosauridae", "Anomoepodidae", "Anthracosauridae", 
  "Antilopidae", "Apternodontidae", "Aquiladelphidae", "Arboroharamiyidae", "Archaeotrogonidae", 
  "Archeriidae", "Arctostylopidae", "Argentinosauridae", "Argyrolagidae", "Arhouriellidae", 
  "Arriagadoolithidae", "Artzosuchidae", "Asiatheriidae", "Asioryctidae", "Atoposauridae", 
  "Ausktribosphenidae", "Australochelyidae", "Avipedidae", "Avisauridae", "Azendohsauridae", 
  "Baenidae", "Balochisauridae", "Baphetidae", "Batrachopodidae", "Baurusuchidae", 
  "Bernissartiidae", "Bishopidae", "Bobolestidae", "Bohaiornithidae", "Bolosauridae", 
  "Bonapartheriidae", "Bondesiidae", "Brachiosauridae", "Bystrowianidae", "Caenagnathidae", 
  "Caerorhachidae", "Cairanoolithidae", "Camarasauridae", "Candidodontidae", "Captorhinidae", 
  "Carcharodontosauridae", "Caudipterygidae", "Ceratopsidae", "Ceratosauridae", "Cetiosauridae", 
  "Chambelestidae", "Changlelestidae", "Chaoyangsauridae", "Chirotheriidae", "Chroniosuchidae", 
  "Chrysochloridae", "Coelophysidae", "Colosteidae", "Compsemydidae", "Compsognathidae", 
  "Conoryctidae", "Crassigyrinidae", "Cricotidae", "Ctenosauriscidae", "Deinocheiridae", 
  "Delatorrichnopodidae", "Dendroolithidae", "Dicraeosauridae", "Dictyoolithidae", "Dimylidae", 
  "Diplocaulidae", "Diplodocidae", "Discosauriscidae", "Dongyangoolithidae", "Doswelliidae", 
  "Drepanosauridae", "Dromaeopodidae", "Dromaeosauridae", "Dryolestidae", "Dryosauridae", 
  "Elginerpetontidae", "Elginiidae", "Elongatoolithidae", "Engellestidae", "Eogyrinidae", 
  "Eoherpetontidae", "Epoicotheriidae", "Eremopezidae", "Erinaceidae", "Erinaceoidae", 
  "Erpetosuchidae", "Erythrosuchidae", "Escavadodontidae", "Eubrontidae", "Euhelopodidae", 
  "Euparkeriidae", "Fabrosauridae", "Faveoloolithidae", "Ferrifronsidae", "Fluvioviridavidae", 
  "Fusioolithidae", "Gansuidae", "Gargantuaviidae", "Geolabididae", "Gephyrostegidae", 
  "Glasbiidae", "Gobioolithidae", "Gobiosuchidae", "Goniopholididae", "Gracilisuchidae", 
  "Gracilitarsidae", "Grallatoridae", "Gruipedidae", "Gspsauridae", "Guaibasauridae", 
  "Gwyneddichniidae", "Gypsonictopidae", "Hadrosauridae", "Hahnodontidae", "Helochelydridae", 
  "Henosferidae", "Herrerasauridae", "Heterodontosauridae", "Holoclemensiidae", "Hongshanornithidae", 
  "Horolodectidae", "Huayangosauridae", "Hylaeochampsidae", "Hypsilophodontidae", "Ichthyostegidae", 
  "Ignotornidae", "Iguanodontidae", "Iguanodontipodidae", "Itasuchidae", "Jaskhadelphyidae", 
  "Jeholosauridae", "Jindongornipodidae", "Jinguofortisidae", "Karpinskiosauridae", "Kermackiidae", 
  "Kermackodontidae", "Kotlassidae", "Krokolithidae", "Kuehneosauridae", "Laevisoolithidae", 
  "Lagerpetidae", "Lanthaniscidae", "Lanthanosuchidae", "Leptictidae", "Leptoceratopsidae", 
  "Lessemsauridae", "Limiavipedidae", "Lithornithidae", "Longipterygidae", "Mahajangasuchidae", 
  "Mamenchisauridae", "Massospondylidae", "Mayulestidae", "Megaloolithidae", "Megalosauridae", 
  "Megaraptoridae", "Meiolaniidae", "Messelirrisoridae", "Metacheiromyidae", "Metriacanthosauridae", 
  "Miacidae", "Micropternodontidae", "Millerettidae", "Mingotheriidae", "Mixodectidae", 
  "Montanoolithidae", "Morsoravidae", "Moyenisauropodidae", "Nanotyrannidae", "Nemegtosauridae", 
  "Neovenatoridae", "Nesophontidae", "Noasauridae", "Nodosauridae", "Notochampsidae", 
  "Nqwebasauridae", "Nycteroleteridae", "Nyctiphruretidae", "Nyctitheriidae", "Nyraniidae", 
  "Oblongoolithidae", "Oligoryctidae", "Ornithomimidae", "Ornithomimipodidae", "Ornithoolithidae", 
  "Ornithosuchidae", "Otozoidae", "Ovaloolithidae", "Oviraptoridae", "Owenettidae", 
  "Oxyaenidae", "Pachycephalosauridae", "Pachycorioolithidae", "Pakisauridae", "Palaeothentidae", 
  "Paliguanidae", "Pantolestidae", "Pappotheriidae", "Parabrontopodidae", "Paraeopentapodiscidae", 
  "Paralligatoridae", "Parapternodontidae", "Parasuchidae", "Pareiasauridae", "Paurodontidae", 
  "Paxavipedidae", "Pediomyidae", "Peirosauridae", "Pengornithidae", "Periptychidae", 
  "Petrolemuridae", "Phaceloolithidae", "Phenacodontidae", "Phenacolophidae", "Piatnitzkysauridae", 
  "Picopsidae", "Pilkipildridae", "Pinnatoolithidae", "Plagiomenidae", "Plateosauridae", 
  "Plesiosoricidae", "Pleurosternidae", "Polyclonoolithidae", "Polydolopidae", "Poposauridae", 
  "Potamogalidae", "Prepidolopidae", "Prismatoolithidae", "Proceratosauridae", "Procolophonidae", 
  "Proganochelyidae", "Prolacertidae", "Proscalopidae", "Proterochampsidae", "Proterochersidae", 
  "Proterogyrinidae", "Proterosuchidae", "Protoceratopsidae", "Protorothyrididae", "Protosuchidae", 
  "Pseudorhyncocyonidae", "Psittacopedidae", "Pucadelphyidae", "Pyrotheridae", "Pyrotheriidae", 
  "Qianshanornithidae", "Rauisuchidae", "Rebbachisauridae", "Remiornithidae", "Rhabdodontidae", 
  "Rhynchosauroidae", "Riojasauridae", "Rosendolopidae", "Rotodactylidae", "Saltasauridae", 
  "Saturnaliidae", "Sauropodidae", "Scansoriopterygidae", "Scelidosauridae", "Schizoouridae", 
  "Scincosauridae", "Sclerosauridae", "Sebecidae", "Sespedectidae", "Seymouriidae", 
  "Shandongornipodidae", "Shartegosuchidae", "Shuvosauridae", "Sichuanchelyidae", "Silesauridae", 
  "Sillustaniidae", "Similifaveoloolithidae", "Sinosauropterygidae", "Solenodontidae", "Soricidae", 
  "Spalacotheriidae", "Spathicephalidae", "Sphagesauridae", "Spheroolithidae", "Spinosauridae", 
  "Stagodontidae", "Stagonolepididae", "Stalicoolithidae", "Stegosauridae", "Stomatosuchidae", 
  "Stromerosuchidae", "Stylinodontidae", "Sudamericidae", "Sulaimanisuchidae", "Sylviornithidae", 
  "Talpidae", "Telmatosauridae", "Tenontosauridae", "Tenrecidae", "Teraterpetidae", 
  "Teratosauridae", "Testudoolithidae", "Tetrapodosauridae", "Thecodontosauridae", "Thereuodontidae", 
  "Therizinosauridae", "Thescelosauridae", "Tinodontidae", "Triassomanthidae", "Trilophosauridae", 
  "Troodontidae", "Tulerpetidae", "Tyrannosauridae", "Tyrannosauripodidae", "Unaysauridae", 
  "Unenlagiidae", "Urocordylidae", "Uruguaysuchidae", "Utegeniidae", "Vastanidae", 
  "Vincelestidae", "Vitakrisauridae", "Viverravidae", "Waggoneriidae", "Weigeltisauridae", 
  "Whatcheeriidae", "Younginidae", "Youngoolithidae", "Zalambdalestidae", "Zhangheotheriidae", 
  "Zhelestidae", "Zygodactylidae"
)

# 2. Non-marine Arthropods
# (Insects, spiders/harvestmen, myriapods, non-marine crustaceans, and arthropod trace fossils)
non_marine_arthropods_family <- c(
  "Aerophasmidae", "Aeroplanidae", "Agaleidae", "Ambloblattidae", "Ampelipteridae", 
  "Anaspididae", "Apheloneuridae", "Archaemiopteridae", "Archipanorpidae", "Asiuropidae", 
  "Baissomantidae", "Baryshnyalidae", "Batkeniidae", "Bechlyidae", "Bojophlebiidae", 
  "Boltonocostidae", "Bradyblattidae", "Cacurgidae", "Callimokaltaniidae", "Camptotaxineuridae", 
  "Carbonoperlidae", "Celliformidae", "Cheliphlebiidae", "Choristosialidae", "Chresmodidae", 
  "Chuchlinidae", "Cicadariae", "Cladochoristidae", "Coprinisphaeridae", "Ctenaenigmatidae", 
  "Dakorhachiidae", "Ditaxineuridae", "Emphylopteridae", "Enigmapteridae", "Ensiferoblattidae", 
  "Entomoolithidae", "Entomoothecichnidae", "Eoblattidae", "Erasipteridae", "Eunemopsidae", 
  "Fatjanopteridae", "Fulgorinidae", "Gallophasmatidae", "Gelasopteridae", "Geraridae", 
  "Gulouidae", "Hebeigrammidae", "Hemizygopteridae", "Huangiopteridae", "Iotacyphidae", 
  "Ischnoneuridae", "Iulidae", "Jarmilidae", "Jerometichenoriidae", "Kalophryganeidae", 
  "Kaltanoneuridae", "Kargalotypidae", "Kennedyidae", "Ladamarekiidae", "Lapeyriidae", 
  "Laurillardiidae", "Lipanellidae", "Litophlebiidae", "Longodidae", "Lophioneuridae", 
  "Magicivenidae", "Mantoblattidae", "Mesephemeridae", "Mesogasteridae", "Mesonetidae", 
  "Mesophlebiidae", "Mesophthiridae", "Mesoplectopteridae", "Metropatoridae", "Micropalentomidae", 
  "Microptysmatidae", "Miracopteridae", "Misthodotidae", "Mitophlebiidae", "Moltenagrionidae", 
  "Montanuraliidae", "Moundthripidae", "Mozomuridae", "Necymylacridae", "Nugonioneuridae", 
  "Oboraneuridae", "Oboriphlebiidae", "Omaliaidae", "Osnabruggialidae", "Palingeniopsidae", 
  "Paurophlebiidae", "Perielytridae", "Permaeschnidae", "Permagrionidae", "Permembiidae", 
  "Permepallagidae", "Permetatoridae", "Permithonidae", "Permoneuridae", "Permophasmatidae", 
  "Permophlebiidae", "Permosialidae", "Permostridulidae", "Petrablattinidae", "Pholidoptilidae", 
  "Pietschellidae", "Podopterygidae", "Polysentoridae", "Polytaxineuridae", "Poroblattinidae", 
  "Priscaenigmatidae", "Prochresmodidae", "Proglomeridae", "Progoneuridae", "Proiulidae", 
  "Protereismatidae", "Protoculidae", "Protomeropidae", "Protomyrmeleontidae", "Pseudaphtoromylacridae", 
  "Pteridomylacridae", "Pygocephalidae", "Saurodectidae", "Saxonagrionidae", "Schizoblattidae", 
  "Schizogoniidae", "Scutigerellidae", "Sharephemeridae", "Sinembiidae", "Sinotriadophlebiidae", 
  "Spiloblattinidae", "Srokalarvidae", "Stereochoristidae", "Stygneidae", "Subioblattidae", 
  "Surijokopsocidae", "Susumaniidae", "Synomaloptilidae", "Syntonopteridae", "Tarsophlebiidae", 
  "Tealliocarididae", "Terminoptysmatidae", "Tetragnathidae", "Tintorinidae", "Toxodotidae", 
  "Triadophlebiidae", "Triadotypidae", "Triassoblattidae", "Triassoephemeridae", "Tshekarcephalidae", 
  "Tshekarchiereidae", "Uninervidae", "Vogesonymphidae", "Voltziaephemeridae", "Voltzialestidae", 
  "Weinberginidae", "Wellingtonellidae", "Westphalopsocidae", "Westphalothripidesidae", "Woodesmidae", 
  "Xamenophlebiidae", "Xenoblattidae", "Xiphopteridae", "Xyloiulidae", "Zoropsocidae", 
  "Zygophlebiidae", "Zygopsocidae"
)

# 3. Freshwater Dwelling
# (Freshwater bony fishes, freshwater molluscs, and freshwater algae)
freshwater_dwelling_family <- c(
  "Asineopidae", "Botryococcaceae", "Ceratodontidae", "Coccolepidae", "Coccolepididae", 
  "Conchopomatidae", "Coregonidae", "Desmidiaceae", "Dictyopygidae", "Gnathorhizidae", 
  "Hydropteridiaceae", "Karaungiridae", "Karaunguriidae", "Kenderlichthyidae", "Kuyangichthyidae", 
  "Lepisosteidae", "Melaniidae", "Melanopsidae", "Neoceratodontidae", "Oedogoniaceae", 
  "Osteolepididae", "Pachychilidae", "Paludomidae", "Pleuroceridae", "Pleuroceriidae", 
  "Ptychoceratodontidae", "Sagenodontidae", "Sphaeropleaceae", "Tarrasiidae", "Thaumaturidae", 
  "Thiaridae", "Zygnemataceae"
)

# 4. Other Non-Marine
# (Land snails, terrestrial plants/hornworts, fungi, and parasites)
other_non_marine_family <- c(
  "Anthracopupidae", "Aspergillaceae", "Chordodidae", "Dendropupidae", "Discidae", 
  "Doliostrobaceae", "Entamoebidae", "Fruiticicoiidae", "Helminthoglyptidae", "Lebachiellaceae", 
  "Notothyladaceae", "Phyllocladineae", "Pleosporaceae", "Protolepidodendraceae", "Pucciniaceae", 
  "Trichopeltaceae"
)

# 5. Marine
# (Marine fishes, marine reptiles, invertebrates, corals, sponges, foraminifera, and macroalgae)
marine_family <- c(
  "Acanthonematidae", "Aclididae", "Acropomatidae", "Actiniidae", "Admetidae", 
  "Aesopichthyidae", "Aipichthyidae", "Aipichthyoididae", "Alpinothalamiidae", "Ambassidae", 
  "Amphinomea", "Ancistrobasidae", "Ancylostylidae", "Andreolepididae", "Angariidae", 
  "Araeonematidae", "Arandaspididae", "Archaeobatidae", "Archaeoscyphidae", "Areneidae", 
  "Ariaspididae", "Aschemocellidae", "Asteriacitidae", "Asteroseriidae", "Astraeidae", 
  "Ataphridae", "Atlantidae", "Aulacoceratidae", "Ausiidae", "Aviculidae", 
  "Aysheaiidae", "Babinkidae", "Bajaichthyidae", "Bandringidae", "Banffiidae", 
  "Barschichthyidae", "Batillariidae", "Bechalidae", "Belemnobatidae", "Bellerophinidae", 
  "Biformitidae", "Boyarinovicyathidae", "Brachytrematidae", "Bunodidae", "Burgundiidae", 
  "Calliostomatidae", "Callyspongiidae", "Caproidae", "Carcassonnellidae", "Cardipeltidae", 
  "Carinariidae", "Catantostomatidae", "Caucasichthyidae", "Centrolepidae", "Centropomidae", 
  "Cephaloraphiditidae", "Cerithiidae", "Chaetodontidae", "Champsodontidae", "Chanoididae", 
  "Charleuxiidae", "Cheirothricidae", "Chilodontaidae", "Chongichthyidae", "Chrysoraphidiidae", 
  "Cingulopsidae", "Circolitidae", "Cirridae", "Claudiosauridae", "Cloudinidae", 
  "Clupavidae", "Coccocephalichthyidae", "Cocculinidae", "Codonophyllidae", "Coelodiscidae", 
  "Coelonotidae", "Coelostylinidae", "Coleodontidae", "Coleolidae", "Colloniidae", 
  "Convolutidae", "Coxiconchiidae", "Cribratinidae", "Criccospongiidae", "Crosseolidae", 
  "Cryptaulacidae", "Ctenaspidae", "Cuvierinidae", "Dialidae", "Diaphanidae", 
  "Diastomatidae", "Diplocercididae", "Dipodiscidae", "Discinocarididae", "Discohelicidae", 
  "Discordichthyidae", "Disjectoporidae", "Dolichometopidae", "Dwykiidae", "Eatoniellidae", 
  "Echinivesidae", "Echmatocrinidae", "Eldoniidae", "Embiotocidae", "Emmelichthyidae", 
  "Emucarididae", "Eotrigonodontidae", "Epigonidae", "Epitoniidae", "Epulotrochidae", 
  "Erniettidae", "Eucochlidae", "Eucyclidae", "Eucycloscalidae", "Eulimidae", 
  "Eurysternidae", "Exelliidae", "Formionidae", "Fossarinidae", "Galeidae", 
  "Ganolytidae", "Gardineriidae", "Gaspestriidae", "Gebrayelichthyidae", "Geraspididae", 
  "Gigantocapulidae", "Gigantodontidae", "Gilpichthyidae", "Goniasmatidae", "Grammysiidae", 
  "Graptolitidae", "Gregoriidae", "Guangweicarididae", "Guerichosteidae", "Guildayichthyidae", 
  "Gyrolepidotidae", "Halkieriidae", "Hallucigeniidae", "Haloceratidae", "Harpacanthidae", 
  "Hazeliidae", "Helenolepididae", "Helminthophyllidae", "Helveticosauridae", "Hetairacyathidae", 
  "Heterolamelliidae", "Hexecontasomatidae", "Hormosinellidae", "Hormosinidae", "Howellidae", 
  "Hyperaspididae", "Imoglobidae", "Ischyrodontidae", "Janthinidae", "Juliidae", 
  "Kasibelinuridae", "Kathemacanthidae", "Khairkhaniidae", "Khasaktidae", "Kinzeriidae", 
  "Kittlidiscidae", "Kootenichelidae", "Kuskokwimiidae", "Kyphosichthyidae", "Lactariidae", 
  "Lagarodontidae", "Lamellivalliidae", "Lancedelliidae", "Laubellidae", "Laugiidae", 
  "Leiognathidae", "Leodicidae", "Lepidopidae", "Leptoscopidae", "Liotiidae", 
  "Listracanthidae", "Litiopidae", "Lophosteidae", "Lugalepididae", "Luiseiidae", 
  "Lyrodesmatidae", "Machaeracanthidae", "Mackenziidae", "Macruridae", "Maikhanellidae", 
  "Malacanthidae", "Marcopoloichthyidae", "Matheriidae", "Menidae", "Mesolepidae", 
  "Mesoprosopidae", "Metacerithiidae", "Metriomphalidae", "Micritivesidae", "Miguashaiidae", 
  "Milleporidae", "Mirandellidae", "Mobergellidae", "Modulidae", "Monodactylidae", 
  "Moronidae", "Moythomasiidae", "Naraoiidae", "Naticopsidae", "Nematoptychiidae", 
  "Neoroemeriidae", "Neptuneidae", "Neridomidae", "Neritariidae", "Neritidae", 
  "Nigriporellidae", "Nododelphinulidae", "Nyctophidae", "Nystiellidae", "Odontogriphidae", 
  "Oeseliidae", "Offacolidae", "Oklahomasomatidae", "Olivooidae", "Omalogyridae", 
  "Omphalosauridae", "Onchidae", "Opabiniidae", "Opisthonematidae", "Opistognathidae", 
  "Orduellinidae", "Orthogonikleithridae", "Orthonematidae", "Ostenoselachidae", "Pagodatrochidae", 
  "Palaeaspidae", "Palaeobergiidae", "Palaeoisopodidae", "Palaeostylidae", "Paropsonemidae", 
  "Parvancorinidae", "Pateropercidae", "Pattersonichthyidae", "Peltocarididae", "Peltogastridae", 
  "Personidae", "Perunelidae", "Pharmacichthyidae", "Phasianellidae", "Phenacolepadidae", 
  "Phragmochaetidae", "Pickworthiidae", "Pileolidae", "Pipisciidae", "Piroutetiidae", 
  "Pituriaspididae", "Plagiascetidae", "Planaxidae", "Plesiochelyidae", "Pleurotomariidae", 
  "Plexauridae", "Polyactinellidae", "Polymixiidae", "Polynemidae", "Polyprionidae", 
  "Polytremariidae", "Pomacentridae", "Pommerozygiidae", "Porivalliidae", "Potamididae", 
  "Powichthyidae", "Praecuvierinidae", "Pragoscutulidae", "Proconulidae", "Prostyliferidae", 
  "Protodontidae", "Protorculidae", "Protostomiidae", "Pseudarcidae", "Pseudoberycidae", 
  "Pseudomelaniidae", "Pseudoturcicidae", "Pseudowortheniellidae", "Pteromidae", "Pterospermellaceae", 
  "Pterotracheidae", "Ptychomphalidae", "Pucapampellidae", "Pycnoidocyathidae", "Pycnosteroididae", 
  "Pygaeidae", "Quasimullidae", "Rastodentidae", "Rebellatricidae", "Reophacidae", 
  "Repropcidae", "Rhabdodermatidae", "Rhaetidiidae", "Rhamphognathidae", "Rhaphischismatidae", 
  "Rhytidopilidae", "Rotadiscidae", "Sabrinellidae", "Saccorhytidae", "Sagrinae", 
  "Salterellidae", "Sanguinolitidae", "Sasseniidae", "Saurosphargidae", "Scaliolidae", 
  "Scatophagidae", "Scenellidae", "Sciaenidae", "Sclarotrardidae", "Scolioraphididae", 
  "Scopelidae", "Seguenziidae", "Siboglinidae", "Siganidae", "Siliquariidae", 
  "Sillaginidae", "Sinuopeidae", "Siphusauctidae", "Skeneidae", "Soanitidae", 
  "Solariellidae", "Spanionematidae", "Sphaerodomidae", "Sphaerodontidae", "Sphyraenidae", 
  "Stiliferidae", "Stoibostrombidae", "Stomiosphaeridae", "Strobeidae", "Stuorellidae", 
  "Styliolinidae", "Sunellidae", "Syringamminidae", "Tangasauridae", "Tanystropheidae", 
  "Tegulidae", "Telamminidae", "Thaididae", "Thaumastophiidae", "Thomasinellidae", 
  "Thoraliidae", "Thrinacodontidae", "Tienshaniscidae", "Tomognathidae", "Trachinidae", 
  "Trachopterygidae", "Trajanellidae", "Traquairaspidae", "Triticitidae", "Trochidae", 
  "Trochosiphoniidae", "Trochotomidae", "Tubulastellidae", "Turbinidae", "Turritellidae", 
  "Tylocarididae", "Ulospongiellidae", "Uranosphaeridae", "Vanikoridae", "Vauxiidae", 
  "Vetulicolidae", "Vetulocystidae", "Wiwaxiidae", "Xeneichthyidae", "Youngolepididae", 
  "Yunannidae", "Zapfellidae", "Zygitidae"
)
################################################################################
#add to the dataset
#tetrapod
tetrapod_family <- no_order[no_order$family %in% non_marine_terrestrial_tetrapods_family,]
terrestrial_tetrapods <- rbind(terrestrial_tetrapods, tetrapod_family)

#arthropod
arthropod_family <- no_order[no_order$family %in% non_marine_arthropods_family,]
terrestrial_arthropods <- rbind(terrestrial_arthropods, arthropod_family)

#freshwater
freshwater_family <- no_order[no_order$family %in% freshwater_dwelling_family,]
freshwater_orders <- rbind(freshwater_orders, freshwater_family)

#other non marine
other_family <- no_order[no_order$family %in% other_non_marine_family,]
other_non_marine <- rbind(other_non_marine, other_family)

#marine
marine_family <- no_order[no_order$family %in% marine_family,]
marine_in_non_marine <- rbind(marine_in_non_marine, marine_family)

################################################################################
#final filtering at genus level
no_family <- no_family[!is.na(no_family$genus),]
no_class <- no_family[which(no_family$class == "NO_CLASS_SPECIFIED"),]
#unfortunatley these entires will not be used
no_family <- no_family[which(no_family$class != "NO_CLASS_SPECIFIED"),]
## genus level is too large therefore it will be grouped at class level for now
levels(factor(no_family$class))

# 1. Non-marine / Terrestrial Tetrapods
# (Amphibians, reptiles, birds, mammals, and terrestrial dinosaur clades)
non_marine_terrestrial_tetrapods_class <- c(
  "Amphibia", "Aves", "Mammalia", "Ornithischia", "Reptilia", "Saurischia"
)

# 2. Non-marine Arthropods
# (Insects, arachnids, centipedes, millipedes, springtails, and freshwater branchiopods)
non_marine_arthropods_class <- c(
  "Arachnida", "Branchiopoda", "Chilopoda", "Collembola", "Insecta", "Myriapoda"
)

# 3. Freshwater Dwelling
# (Freshwater microalgae preserving siliceous stomatocysts in lacustrine deposits)
freshwater_dwelling_class <- c(
  "Chrysophyceae"
)

# 4. Other Non-Marine
# (Terrestrial earthworms/leeches, parasitic flukes, and soil/peat amoeboids)
other_non_marine_class <- c(
  "Clitellata", "Rhizopodea", "Trematoda"
)

# 5. Marine
# (Predominantly marine fish, marine invertebrates, corals, sponges, trilobite-relatives, microfossils, and macroalgae)
marine_class <- c(
  "Acanthodii", "Actinopterygii", "Agnatha", "Algae", "Anthozoa", 
  "Archaeocyatha", "Artiopoda", "Bivalvia", "Calcarea", "Chondrichthyes", 
  "Conodonta", "Cyclostomi", "Cyclozoa", "Demospongiae", "Dinocaridida", 
  "Erniettomorpha", "Galeaspida", "Gastropoda", "Hexanauplia", "Hydroconozoa", 
  "Hydrozoa", "Ichthyostraca", "Malacostraca", "Marrellomorpha", "Medusae", 
  "Myxini", "Nektaspidida", "Osteichthyes", "Osteostraci", "Petromyzontida", 
  "Placodermi", "Polychaeta", "Polyhymenophora", "Pteraspidomorpha", "Pteraspidomorphi", 
  "Pycnogonida", "Remipedia", "Scaphopoda", "Scyphozoa", "Spirotrichea", 
  "Stromatoporoidea", "Tentaculita", "Tergomya", "Thecostraca", "Thelodonti", 
  "Thylacocephala", "Vetulicolida", "Xiphosura"
)
#add to the dataset
#tetrapod
tetrapod_family <- no_order[no_order$family %in% non_marine_terrestrial_tetrapods_family,]
terrestrial_tetrapods <- rbind(terrestrial_tetrapods, tetrapod_family)

#arthropod
arthropod_family <- no_order[no_order$family %in% non_marine_arthropods_family,]
terrestrial_arthropods <- rbind(terrestrial_arthropods, arthropod_family)

#freshwater
freshwater_family <- no_order[no_order$family %in% freshwater_dwelling_family,]
freshwater_orders <- rbind(freshwater_orders, freshwater_family)

#other non marine
other_family <- no_order[no_order$family %in% other_non_marine_family,]
other_non_marine <- rbind(other_non_marine, other_family)

#marine
marine_family <- no_order[no_order$family %in% marine_family,]
marine_in_non_marine <- rbind(marine_in_non_marine, marine_family)

################################################################################
#filter this to the abundance data
# filter to known abundance units
terrestrial_tetrapod_abun <- subset(terrestrial_tetrapods, abund_unit!="")
terrestrial_arthropod_abun <- subset(terrestrial_arthropods, abund_unit!="")
freshwater_abun <- subset(freshwater_orders, abund_unit!="")
terrestrial_other_abun <- subset(other_non_marine, abund_unit!="")
marine_non_marine_abun <- subset(marine_in_non_marine, abund_unit!="")


#check the abundance units
table(terrestrial_tetrapod_abun$abund_unit)
table(terrestrial_arthropod_abun$abund_unit)
table(freshwater_abun$abund_unit)
table(terrestrial_other_abun$abund_unit)
table(marine_non_marine_abun$abund_unit)

# filter to only count data     
terrestrial_tetrapod_abun <- subset(terrestrial_tetrapod_abun, abund_unit=="individuals" | abund_unit=="specimens")
terrestrial_tetrapod_abun <- terrestrial_tetrapod_abun[which(terrestrial_tetrapod_abun$abund_value != ""),]

terrestrial_arthropod_abun <- subset(terrestrial_arthropod_abun, abund_unit=="individuals" | abund_unit=="specimens")
terrestrial_arthropod_abun <- terrestrial_arthropod_abun[which(terrestrial_arthropod_abun$abund_value != ""),]

freshwater_abun <- subset(freshwater_abun, abund_unit=="individuals" | abund_unit=="specimens")
freshwater_abun <- freshwater_abun[which(freshwater_abun$abund_value != ""),]

marine_non_marine_abun <- subset(marine_non_marine_abun, abund_unit=="individuals" | abund_unit=="specimens")
marine_non_marine_abun <- marine_non_marine_abun[which(marine_non_marine_abun$abund_value != ""),]

terrestrial_other_abun <- subset(terrestrial_other_abun, abund_unit=="individuals" | abund_unit=="specimens")
terrestrial_other_abun <- terrestrial_other_abun[which(terrestrial_other_abun$abund_value != ""),]

# transform abundances to numeric and round to integers
abund.tet <- round(as.numeric(terrestrial_tetrapod_abun$abund_value))
abund.art <- round(as.numeric(terrestrial_arthropod_abun$abund_value))
abund.fre <- round(as.numeric(freshwater_abun$abund_value))
abund.non <- round(as.numeric(marine_non_marine_abun$abund_value))
abund.oth <- round(as.numeric(terrestrial_other_abun$abund_value))

# merge with original data (for later checking)
terrestrial_tetrapod_abun <- data.frame(terrestrial_tetrapod_abun, abund.tet)
terrestrial_arthropod_abun <- data.frame(terrestrial_arthropod_abun, abund.art)
freshwater_abun <- data.frame(freshwater_abun, abund.fre)
marine_non_marine_abun <- data.frame(marine_non_marine_abun, abund.non)
terrestrial_other_abun <- data.frame(terrestrial_other_abun, abund.oth)

# check sum of counts by collection
sums.tet <- tapply(terrestrial_tetrapod_abun$abund.tet, terrestrial_tetrapod_abun$collection_no, sum)
sums.art <- tapply(terrestrial_arthropod_abun$abund.art, terrestrial_arthropod_abun$collection_no, sum)
sums.fre <- tapply(freshwater_abun$abund.fre, freshwater_abun$collection_no, sum)
sums.non <- tapply(marine_non_marine_abun$abund.non, marine_non_marine_abun$collection_no, sum)
sums.oth <- tapply(terrestrial_other_abun$abund.oth, terrestrial_other_abun$collection_no, sum)

# maintain only those collections where the sum of specimens is at least 30
s.tet <- names(sums.tet[sums.tet>29])
s.art <- names(sums.art[sums.art>29])
s.fre <- names(sums.fre[sums.fre>29])
s.non <- names(sums.non[sums.non>29])
s.oth <- names(sums.oth[sums.oth>29])

#subsetting with collections having at least 30 individuals 
terrestrial_tet_abun_1 <- subset(terrestrial_tetrapod_abun, collection_no %in% s.tet)

terrestrial_art_abun_1 <- subset(terrestrial_arthropod_abun, collection_no %in% s.art)

freshwater_abun_1 <- subset(freshwater_abun, collection_no %in% s.fre)

marine_abun_1 <- subset(marine_non_marine_abun, collection_no %in% s.non)

other_abun_1 <- subset(terrestrial_other_abun, collection_no %in% s.oth)

# maintain only collections with more than 2 species
specs.tet <- table(terrestrial_tet_abun_1$collection_no)

specs.art <- table(terrestrial_art_abun_1$collection_no)

specs.fre <- table(freshwater_abun_1$collection_no)

specs.mar <- table(marine_abun_1$collection_no)

specs.oth <- table(other_abun_1$collection_no)

#filter for having at least 3 species in the collection to consider it as an ecological communities 
species.tet <- names(specs.tet[specs.tet>2])
species.art <- names(specs.art[specs.art>2])
species.fre <- names(specs.fre[specs.fre>2])
species.mar <- names(specs.mar[specs.mar>2])
species.oth <- names(specs.oth[specs.oth>2])

#subsetting data so that each collection has more than 2 species 
terrestrial_tet_abun_2 <- subset(terrestrial_tet_abun_1, collection_no %in% species.tet)

terrestrial_art_abun_2 <- subset(terrestrial_art_abun_1, collection_no %in% species.art)

freshwater_abun_2 <- subset(freshwater_abun_1, collection_no %in% species.fre)

marine_abun_2 <- subset(marine_abun_1, collection_no %in% species.mar)

other_abun_2 <- subset(other_abun_1, collection_no %in% species.oth)

#check that data
#stages present
sort(unique(terrestrial_tet_abun_2$stg))
levels(factor(terrestrial_tet_abun_2$class))

sort(unique(terrestrial_art_abun_2$stg))
levels(factor(terrestrial_art_abun_2$class))

sort(unique(freshwater_abun_2$stg))
levels(factor(freshwater_abun_2$class))

sort(unique(marine_abun_2$stg))
levels(factor(marine_abun_2$class))

sort(unique(other_abun_2$stg))
levels(factor(other_abun_2$class))
################################################################################

#export for analyses

write.csv(terrestrial_tet_abun_2, "data/tetrapod_abu.csv", row.names=F)

write.csv(terrestrial_art_abun_2, "data/arthropod_abu.csv", row.names=F)

write.csv(freshwater_abun_2, "data/freshwater_abu.csv", row.names=F)

write.csv(marine_abun_2, "data/marine_in_nonmarine_abu.csv", row.names=F)

write.csv(other_abun_2, "data/terr_other_abu.csv", row.names=F)
################################################################################
#divide plants and algae
no_family <- plants_algae[which(plants_algae$family == "NO_FAMILY_SPECIFIED"),]
plants_algae <- plants_algae[which(plants_algae$family != "NO_FAMILY_SPECIFIED"),]

levels(factor(plants_algae$family))

terrestrial_families <- c(
  "Acanthaceae", "Acrostichaceae", "Actinidiaceae", "Adoxaceae",
  "Agavaceae", "Aizoaceae", "Akaniaceae", "Alangiaceae",
  "Alethopteridaceae", "Alstroemeriaceae", "Altingiaceae", "Amaranthaceae",
  "Anacardiaceae", "Anemiaceae", "Aneurophytaceae", "Angaropeltidaceae",
  "Annonaceae", "Anomodontaceae", "Aoujgaliaceae", "Aphralysiaceae",
  "Apiaceae", "Apocynaceae", "Aquifoliaceae", "Araceae",
  "Arachnoidiscaceae", "Araliaceae", "Araucariaceae", "Archaefructaceae",
  "Archaeocalamitaceae", "Archaeolithophyllaceae", "Archaeopteridaceae", "Arecaceae",
  "Aristolochiaceae", "Arkhangelskiellaceae", "Asphodelaceae", "Aspideae",
  "Aspleniaceae", "Asteliaceae", "Asteraceae", "Atherospermataceae",
  "Athyriaceae", "Balsaminaceae", "Beaniaceae", "Bennettitaceae",
  "Berberidaceae", "Betulaceae", "Bignoniaceae", "Biscutaceae",
  "Bixaceae", "Blechnaceae", "Bombacaceae", "Boraginaceae",
  "Brachyphyllaceae", "Brassicaceae", "Burseraceae", "Buxaceae",
  "Calamitaceae", "Calamopityaceae", "Calcifoliaceae", "Calophyllaceae",
  "Calycanthaceae", "Calyculaceae", "Campanulaceae", "Cannabaceae",
  "Cannaceae", "Capparidaceae", "Caprifoliaceae", "Cardiolepidaceae",
  "Caryophyllaceae", "Casuarinaceae", "Caytoniaceae", "Celastraceae",
  "Cephaloziaceae", "Cercidiphyllaceae", "Chabakoviacea", "Cheirolepidiaceae",
  "Chenopodiaceae", "Chloranthaceae", "Chuariaceae", "Cistaceae",
  "Clavatoraceae", "Cleomaceae", "Clethraceae", "Clusiaceae",
  "Combretaceae", "Commelinacea", "Compsostrobaceae", "Connaraceae",
  "Convolvulaceae", "Cooksoniaceae", "Corallinaceae", "Cordaitaceae",
  "Cordaitanthaceae", "Coriariaceae", "Cornaceae", "Corystospermaceae",
  "Crassulaceae", "Cucurbitaceae", "Cunoniaceae", "Cupressaceae",
  "Cyatheaceae", "Cycadaceae", "Cyclanthaceae", "Cyperaceae",
  "Davalliaceae", "Dennstaedtiaceae", "Dicksoniaceae", "Dicranaceae",
  "Dictyopteridiaceae", "Didymelaceae", "Dilleniaceae", "Dioscoreaceae",
  "Diploporaceae", "Dipteridaceae", "Dipterocarpaceae", "Donezellidae",
  "Droseraceae", "Drupaceae", "Dryopteridaceae", "Dzhulfanellaceae",
  "Ebenaceae", "Elaeagnaceae", "Elaeocarpaceae", "Elkinsiaceae",
  "Epacridaceae", "Ephedraceae", "Equisetaceae", "Ericaceae",
  "Eriocaulaceae", "Escalloniaceae", "Eucommiaceae", "Euphorbiaceae",
  "Eustephaniaceae", "Fabaceae", "Fagaceae", "Flacourtiaceae",
  "Flagellariaceae", "Frullaniaceae", "Fumariaceae", "Garwoodiaceae",
  "Gentianaceae", "Geraniaceae", "Gigantopteridaceae", "Ginkgoaceae",
  "Gleicheniaceae", "Glossophyllaceae", "Goodeniaceae", "Grossulariaceae",
  "Gunneraceae", "Halimedaceae", "Haloragaceae", "Haloragidaceae",
  "Hamamelidaceae", "Heliotropiaceae", "Humiriaceae", "Hymenophyllaceae",
  "Hypericaceae", "Hypnaceae", "Icacinaceae", "Isoetaceae",
  "Iteaceae", "Juglandaceae", "Juncaceae", "Jurinodendraceae",
  "Karkeniaceae", "Lamiaceae", "Lauraceae", "Lebachiaceae",
  "Lecythidaceae", "Leeaceae", "Lejeuneaceae", "Lentibulariaceae",
  "Lepidocarpaceae", "Lepidodendraceae", "Leuthardtiaceae", "Liliaceae",
  "Lindsaeaceae", "Loganiaceae", "Loranthaceae", "Loxsomataceae",
  "Ludloviaceae", "Lycopodiaceae", "Lyginopteridaceae", "Lygodiaceae",
  "Lythraceae", "Magnoliaceae", "Malpighiaceae", "Malvaceae",
  "Marantaceae", "Marattiaceae", "Marchantiaceae", "Mastixiaceae",
  "Matatiellaceae", "Matoniaceae", "Mazaganellaceae", "Medullosaceae",
  "Melastomataceae", "Meliaceae", "Menispermaceae", "Menyanthaceae",
  "Mesophyllaceae", "Micropeltaceae", "Mimosaceae", "Mniaceae",
  "Monimiaceae", "Montiaceae", "Moraceae", "Musaceae",
  "Myricaceae", "Myristicaceae", "Myrsinaceae", "Myrtaceae",
  "Neckeraceae", "Nephrolepidaceae", "Neuropteridae", "Nilssoniaceae",
  "Nothofagaceae", "Nyctaginaceae", "Nyssaceae", "Olacaceae",
  "Oleaceae", "Onagraceae", "Onocleaceae", "Ophioglossaceae",
  "Orchidaceae", "Osmundaceae", "Oxalidaceae", "Palaeoaplysinidae",
  "Palaoaplysinaceae", "Palissyaceae", "Pandanaceae", "Papilionaceae",
  "Paracryphiaceae", "Passifloraceae", "Peltaspermaceae", "Pentaphylacaceae",
  "Phyllanthaceae", "Phyllothecaceae", "Phytolaccaceae", "Picrodendraceae",
  "Pinaceae", "Pinnulariaceae", "Piperaceae", "Pittosporaceae",
  "Pityeae", "Plagiochilaceae", "Plantaginaceae", "Platanaceae",
  "Pleuromeiaceae", "Poaceae", "Podocarpaceae", "Polemoniaceae",
  "Polygalaceae", "Polygonaceae", "Polypodiaceae", "Pomaceae",
  "Pontederiaceae", "Porocharaceae", "Primulaceae", "Priscaceae",
  "Proteaceae", "Protoperidiniaceae", "Psilophytaceae", "Psilotaceae",
  "Pteridaceae", "Pteridophyllaceae", "Pylaisiadelphaceae", "Radialiplicataceae",
  "Radulaceae", "Ranunculaceae", "Restionaceae", "Rhamnaceae",
  "Rhizophoraceae", "Rhyniaceae", "Ricciaceae", "Ripogonaceae",
  "Rosaceae", "Rubiaceae", "Rutaceae", "Sabiaceae",
  "Saccolomataceae", "Salicaceae", "Santalaceae", "Sapindaceae",
  "Sapotaceae", "Saxifragaceae", "Schisandraceae", "Schizaeaceae",
  "Schizeaceae", "Schoepfiaceae", "Sciadopityaceae", "Scrophulariaceae",
  "Selaginellaceae", "Sigillariaceae", "Simaroubaceae", "Smilacaceae",
  "Solanaceae", "Sonneratiaceae", "Sparganiaceae", "Sphagnaceae",
  "Sphenopteridaceae", "Stacheinaceae", "Stachyuraceae", "Staphyleaceae",
  "Stemonuraceae", "Sterculiaceae", "Stylidiaceae", "Styracaceae",
  "Symplocaceae", "Tamaricaceae", "Tapisciaceae", "Taxaceae",
  "Taxodiaceae", "Tchernoviaceae", "Tempskyaceae", "Ternstroemiaceae",
  "Tetrameristaceae", "Theaceae", "Thelypteridaceae", "Thuidiaceae",
  "Thymelaeaceae", "Thyrsopteridaceae", "Tiliaceae", "Toretziaceae",
  "Trichopityaceae", "Trimeniaceae", "Trimerophytaceae", "Triploporellaceae",
  "Triuridaceae", "Trochodendraceae", "Tubicaulidaceae", "Typhaceae",
  "Udoteaceae", "Ulmaceae", "Umkomasiaceae", "Urticaceae",
  "Vacciniaceae", "Valerianaceae", "Verbenaceae", "Vetlugospermaceae",
  "Violaceae", "Vitaceae", "Vojnovskyaceae", "Voltziaceae",
  "Welwitschiaceae", "Wetheredellidae", "Williamsoniaceae", "Winteraceae",
  "Xyridaceae", "Zamiaceae", "Zingiberaceae", "Zygophyllaceae",
  "Zygopteridaceae"
)

terrestrial_plant <- plants_algae[plants_algae$family %in% terrestrial_families,]
other_plant_algae <- plants_algae[!plants_algae$family %in% terrestrial_families,]

#################################################################################
#at gebus
dput(levels(factor(no_family$genus)))

terrestrial_genera <- c(
  "Abietites", "Abietopitys", "Acanthodiscus", "Acanthotriletes", "Accintisporites",
  "Achradosporis", "Acrocarpus", "Actinotheca", "Actinoxylon", "Acylomurus",
  "Aequitriradites", "Aethophyllum", "Afropollis", "Aglaoreidia", "Ailanthipites",
  "Aiora", "Aireiana", "Alaticolpites", "Alatocarpus", "Albertia",
  "Albertipollenites", "Alcicornopteris", "Aldorfia", "Alisporites", "Allicospermum",
  "Almargemia", "Amdrupia", "Amphidoxodendron", "Amphorispermum", "Amyelon",
  "Anacolosidites", "Anapiculatisporites", "Androvettia", "Aneimidium", "Aneimites",
  "Angarocarpus", "Angulocellularia", "Angusticellularia", "Ankyropteris", "Annalepis",
  "Annalepis (Tomiostrobus)", "Annellus", "Annularia", "Annulariopsis", "Annulispora",
  "Anomopteris", "Anomozamites", "Anotopteris", "Anthocerisporis", "Anthoceros",
  "Anthrophyopsis", "Apiculatasporites", "Apiculatisporis", "Apiculiretusispora", "Apoldia",
  "Appendicisporites", "Appomatoxia", "Aquilapollenites", "Arachnoxylon", "Araliaceoipollenites",
  "Araliophyllum", "Araliopsoides", "Araripia", "Arberia", "Arberiella",
  "Arcellites", "Archaeobatophora", "Archaeocalamites", "Archaeopitys", "Archaeopteridium",
  "Archaeosigillaria", "Archaeosperma", "Arctobaiera", "Argophyllum", "Argyrodendron",
  "Aricycas", "Arisada", "Arthroxylon", "Arundo", "Aspidistes",
  "Asteropollis", "Asterotheca", "Asteroxylon", "Astromyelon", "Athrotaxites",
  "Atlanticoxylon", "Auriculiidites", "Auritulinasporites", "Baculamonocolpites", "Bacumorphomonocolpites",
  "Bacutriletes", "Baieroxylon", "Balanops", "Baragwanathia", "Barinophyton",
  "Barrandeina", "Basilicostephanus", "Basopollis", "Beauprea", "Bennetticarpus",
  "Bennettitaepollenites", "Bennettiteaepollenites", "Bernoullia", "Bevhalstea", "Bevocastria",
  "Biantholithus", "Biarmobaiera", "Bicoemplectopteris", "Bilignea", "Bilsdalea",
  "Biretisporites", "Birsinghpuria", "Bjuvia", "Blasaria", "Botrychiopsis",
  "Botryopteris", "Bowmanites", "Braseniella", "Brenneripollis", "Brevicolporites",
  "Brevitricolpites", "Brittsia", "Brongniartites", "Bryokhutuliinia", "Bucklandia",
  "Bucklandiopsis", "Bulbospermum", "Bureja", "Buriadia", "Buteoxylon",
  "Buttinia", "Bysmatospermum", "Caesalpinites", "Caesarea", "Cairoa",
  "Calamophyton", "Calamospora", "Calathiops", "Calathospermum", "Callaiosphaeridium",
  "Callistophyton", "Callistopollenites", "Callixylon", "Caloda", "Camarozonosporites",
  "Camptosperma", "Canninginopsis", "Capsispora", "Capsulites", "Cardiocarpum",
  "Cardiocarpus", "Cardioneura", "Cardiopteridium", "Carpestella", "Carpolithus",
  "Catenalis", "Cavitatus", "Cedripites", "Celastrophyllum", "Cephalotaxites",
  "Ceratosporites", "Cerebropollenites", "Chaetocladus", "Chaloneria", "Chansitheca",
  "Chasea", "Cheirophyllum", "Cheirostrobus", "Chelepteris", "Chiropteris",
  "Chlamydophorella", "Chondrides", "Chrysotheca", "Chuvashovia", "Cingulatisporites",
  "Cingutriletes", "Circulina", "Cladites", "Cladophlebis", "Cladoxylon",
  "Clavamonocolpites", "Clavatisporites", "Clavatosporis", "Clavatricolpites", "Clavatriletes",
  "Clavicula", "Clepsydropsis", "Clwydia", "Collospermum", "Colombipollis",
  "Colpodexylon", "Columbiapora", "Comia", "Complexiopollis", "Concavisporites",
  "Concavissimisporites", "Condylites", "Conites", "Connexia", "Conostoma",
  "Constructipollenites", "Converrucosisporites", "Convolutispora", "Cooksonia", "Coptospora",
  "Corannulus", "Cordaianthus", "Cordaicarpus", "Cordaicladus", "Cordaites",
  "Corinna", "Cornucarpus", "Corynepteris", "Cosmiodiscus", "Costopyxis",
  "Couperisporites", "Cranwellia", "Crassidenticulum", "Crassitricolporites", "Crassoretitriletes",
  "Cratonia", "Crenaticaulis", "Cretaceoxylon", "Cristaeturites", "Cronquistiflora",
  "Crossotheca", "Crototricolpites", "Crussolia", "Ctenolophonidites", "Ctenopteris",
  "Ctenozamites", "Cupanoides", "Cupressinoxylon", "Cupressoconus", "Cupuliferoidaepollenites",
  "Curvimonocolpites", "Cussia", "Cyathidites", "Cycadeospermum", "Cycadocarpidium",
  "Cycadolepis", "Cycadophyllum", "Cycadopites", "Cycadopsis", "Cyclodendron",
  "Cylindropodium", "Cylostrobus", "Cymatiogalea", "Cymatogonia", "Cynepteris",
  "Cyperites", "Czekanowskia", "Dactylethrophyllum", "Daktylethra", "Dalyia",
  "Dammarophyllum", "Danaeides", "Danea", "Darlingia", "Darneya",
  "Dawsoniolithon", "Dawsonites", "Dechellyia", "Decussosporites", "Dejaxpollenites",
  "Delesserites", "Deltoidospora", "Deltolepis", "Densoisporites", "Desmekalamos",
  "Desmiophyllum", "Detrusandra", "Dichopteris", "Dichotomopteris", "Dicksonites",
  "Dicladia", "Dicolpopollis", "Dicotetradites", "Dicotylophyllum", "Dicranophyllum",
  "Dictyocallipteridium", "Dictyopteridium", "Dictyotosporites", "Dictyoxylon", "Dictyozamites",
  "Diettertia", "Diichnia", "Dinophyton", "Dioonitocarpidium", "Diplazites",
  "Diplolabis", "Diplothmema", "Disphaerogena", "Dispinodiscus", "Distichophytum",
  "Dizeugotheca", "Dolianitia", "Dolichosperma", "Doratophyllum", "Dorycordaites",
  "Drepanophycus", "Drepanotheca", "Drepanozamites", "Drewria", "Dryadopollis",
  "Dryoxylon", "Duplexisporites", "Duplotriporites", "Dutoitia", "Eboracia",
  "Echimonocolpites", "Echinatisporis", "Echiperiporites", "Echitricolpites", "Eddya",
  "Elaterites", "Elaterocolpites", "Elaterosporites", "Ellesmeris", "Ellipsoidictyum",
  "Emphanisporites", "Emplectopteridium", "Emplectopteris", "Endressinia", "Ensete",
  "Entropezites", "Entylissa", "Enzonalasporites", "Eocooksonia", "Eoginkgoites",
  "Eophyllophyton", "Eospermatopteris", "Ephedripites", "Epithelion", "Equisetosporites",
  "Eretmonia", "Eretmophyllum", "Eristophyton", "Erlansonisporites", "Ernestiodendron",
  "Eskdalia", "Etapteris", "Eucommiidites", "Eurossia", "Eurystoma",
  "Eviostachya", "Exechinocarpus", "Exesipollenites", "Exocarpos", "Falcisporites",
  "Fasciostomia", "Favitricolporites", "Fefilopteris", "Feildenia", "Feistmantelia",
  "Filicites", "Flemingites", "Forcipites", "Foveogleicheniidites", "Foveomonocolpites",
  "Foveosporites", "Foveotricolpites", "Foveotricolporites", "Foveotriletes", "Foveotriporites",
  "Fraxinoipollenites", "Fraxinopsis", "Frenelites", "Freycinetia", "Furcifolium",
  "Furcula", "Fuxianospira", "Galeacornea", "Gambierina", "Gangamopteris",
  "Gemmamonocolpites", "Gemmatricolpites", "Genomosperma", "Gigantonoclea", "Gilboaphyton",
  "Ginkgoites", "Ginkgophyllum", "Ginkgophyton", "Ginkgoxylon", "Girtya",
  "Gladius", "Gleditsia", "Glenrosa", "Glossopteris", "Glottophyllum",
  "Glyptolepis", "Gnetaceaepollenites", "Gnetopsis", "Goeppertella", "Gomphostrobus",
  "Gondwanidium", "Goniolina", "Goniothecium", "Gontriglossa", "Gosslingia",
  "Grammaephloios", "Granulatisporites", "Grapnelispora", "Graticula", "Guangxilamina",
  "Guycampbellia", "Haiburnia", "Haitingeria", "Halonia", "Haloragacidites",
  "Hartzia", "Heidiphyllum", "Heilungia", "Hepaticites", "Herendeenia",
  "Heslertonia", "Heterangium", "Heterocolpites", "Heterolepis", "Heterotheca",
  "Hexacolpites", "Hiltonia", "Hoegisporis", "Holkopollenites", "Hornea",
  "Horneophyton", "Horniella", "Horstisporites", "Hostinella", "Hughesisporites",
  "Huttonia", "Hydrasperma", "Hyenia", "Hymenaea", "Hymenophyllites",
  "Hyrcanopteris", "Iberopora", "Icacinoxylon", "Ilfeldia", "Impardecispora",
  "Inaperturopollenites", "Incisoria", "Indopolia", "Iniopteris", "Integritetradites",
  "Interlobulites", "Interulobites", "Intia", "Intrareticulitis", "Iridopteris",
  "Irvingbaileya", "Ischyosporites", "Isiolopteris", "Isoetodendron", "Ixostrobus",
  "Izhella", "Javelinoxylon", "Jenkinsella", "Jidopteris", "Johnstonia",
  "Jungermanniopsis", "Kankakeea", "Kannoa", "Karinopteris", "Karpinskya",
  "Karstenia", "Katasiopteris", "Kegelidium", "Kenella", "Kidstoniella",
  "Kordephyton", "Korystocysta", "Kraeuselisporites", "Krauselcladus", "Krutzschipollis",
  "Kuglerina", "Kurtziana", "Kyrtomisporis", "Lacoea", "Ladakhipollenites",
  "Laenigma", "Laevigatasporites", "Lagenella", "Lagenoidea", "Lagenospermum",
  "Lagenostoma", "Lakiapollis", "Lanagiopollis", "Lanceolatus", "Landonia",
  "Langiella", "Laricoidites", "Laurelites", "Lebachia", "Lefipania",
  "Leguminanthus", "Leioaletes", "Leiotriletes", "Lepidocarpon", "Lepidodendropsis",
  "Lepidosigillaria", "Lepidostrobus", "Leptodiscus", "Leptophloeum", "Leptostrobus",
  "Lescuropteris", "Levicaulis", "Leyrida", "Libocedrites", "Lidgettonia",
  "Lilingostrobus", "Linguifolium", "Linoporella", "Lithocodium", "Lobatannularia",
  "Lobatopteris", "Lobifolia", "Lomatopteris", "Lonchopteris", "Longetia",
  "Lophoderma", "Loranthacites", "Lorophyton", "Lunzia", "Lusatisporis",
  "Lutuginia", "Lycoperdites", "Lycopodiophloios", "Lycopodiopsis", "Lycopogenia",
  "Lycospora", "Lycostachys", "Lyginorachis", "Lygodiidites", "Lygodioisporites",
  "Lymingtonia", "Macropterygium", "Macrostachya", "Macrotaeniopteris", "Macrotorellia",
  "Maheshwariella", "Maldeotaina", "Malvacipollis", "Marantoidea", "Marcoduria",
  "Marcouia", "Margophyton", "Maroesia", "Marpolia", "Marskea",
  "Marzaria", "Masculostrobus", "Matonisporites", "Mediaria", "Membranilarnacia",
  "Membranophoridium", "Menselina", "Mesoagaracites", "Mesosingeria", "Mesostrobus",
  "Mesoxylon", "Mesoxylopsis", "Metaclepsydropsis", "Metcalfeoxylon", "Metzgeriites",
  "Miadesmia", "Microfoveolatosporis", "Microreticulatisporites", "Microspermopteris", "Microzygia",
  "Minerisporites", "Minylitha", "Mixoneura", "Monanthesia", "Monocolpopollenites",
  "Monolete", "Monolites", "Monoporites", "Monosulcites", "Montenegrella",
  "Morania", "Mosacaulis", "Mtchedlishvilia", "Multiporopollenites", "Muricingulisporis",
  "Murospora", "Muscites", "Mussooriella", "Myriotheca", "Myrtaceidites",
  "Nelsoniella", "Neobrunia", "Neocalamostachys", "Neokoretrophyllites", "Neomariopteris",
  "Neosphaera", "Nephropsis", "Neriopteris", "Neuropteridium", "Nevesisporites",
  "Niayssioidea", "Nigeripollis", "Nilsonia", "Nilssoniopteris", "Nodosisporites",
  "Noeggerathia", "Noferinia", "Norwoodia", "Nothia", "Nothofagidites",
  "Nuia", "Nummulospermum", "Nyssapollenites", "Nystroemia", "Oculopollis",
  "Odontotropis", "Oleandridium", "Omphalotheca", "Oodnadattia", "Orthozygus",
  "Osmundacidites", "Otofeistia", "Otozamites", "Ottokaria", "Ovalipollis",
  "Oxroadia", "Pabiania", "Pachylepis", "Palaeocarpus", "Palaeocyparis",
  "Palaeodichelyma", "Palaeogaster", "Palaeogleichenia", "Palaeognetaleana", "Palaeopiceoxylon",
  "Palaeovittaria", "Palambages", "Paleocaesalpiniaceaepites", "Paleoenkianthus", "Paleosantalaceaepites",
  "Palispermum", "Palmatopteris", "Pandemophyllum", "Papillopollis", "Paraalnipollenites",
  "Paracalamites", "Paracycas", "Paradoxopteris", "Paradoxoxylon", "Paraevansia",
  "Paragondwanidium", "Paralecaniella", "Paralycopodites", "Paranocladus", "Paraphyllanthoxylon",
  "Parcisporites", "Parsonsidites", "Parviprojectus", "Passalostrobus", "Patagoflora",
  "Paulophyton", "Paurodendron", "Pecopteris", "Pecopteris (Alethopteris)", "Pelourdea",
  "Pemma", "Penetetrapites", "Peninsulapollis", "Pennipollis", "Pennsylvanioxylon",
  "Peponia", "Perezlaria", "Perimneste", "Perimonoletes", "Perinopollenites",
  "Periporopollenites", "Periptera", "Periretisyncolpites", "Permotheca", "Petalostigma",
  "Petrascula", "Petrophiloides", "Phenanthera", "Phimopollenites", "Phoenicopsis",
  "Phylladelphia", "Physostoma", "Piceites", "Pietzschia", "Pilasporites",
  "Pilosisporites", "Pitus", "Pityocladus", "Pityophyllum", "Placklesia",
  "Plagiozamites", "Planisporites", "Planoxylon", "Platycardia", "Platylepis",
  "Plicapollis", "Plicatella", "Plumsteadia", "Poacordaites", "Polycingulatisporites",
  "Polycolpites", "Polyedryxium", "Polymorphopteris", "Polypodiaceoisporites", "Polypodiidites",
  "Polypodiisporites", "Polypodites", "Polyporina", "Polyxylon", "Porostrobus",
  "Porotheca", "Pramelreuthia", "Praturlonella", "Prismostylus", "Proteokalon",
  "Protoblechnum", "Protocalamostachys", "Protocephalopteris", "Protoclepsydropsis", "Protolepidodendron",
  "Protophyllocladoxylon", "Protopitys", "Protopodocarpoxylon", "Protopteridium", "Protosphagnum",
  "Prototaxodioxylon", "Prototaxoxylon", "Psalixochlaena", "Pseudoactinoporella", "Pseudoaraucarites",
  "Pseudocycas", "Pseudodanaeopsis", "Pseudodimerogramma", "Pseudoepimastopora", "Pseudopalaeoporella",
  "Pseudoplicapollis", "Pseudoptilophyllum", "Pseudopyxilla", "Pseudosagenopteris", "Pseudosporochnus",
  "Pseudovoltzia", "Pseudowinterapollis", "Psilabrevitricolpites", "Psilabrevitricolporites", "Psilamonocolpites",
  "Psilastephanocolpites", "Psilastephanocolporites", "Psilastephanoporites", "Psilatricolpites", "Psilatricolporites",
  "Psilatriletes", "Psilodendrion", "Psilophytites", "Psygmophyllum", "Pteridotheca",
  "Pterophyllum", "Pterotheca", "Pterygopteris", "Ptilophyllum", "Ptychocarpus",
  "Punctatosporites", "Pyrgodiscus", "Pyrocyclus", "Quadraplanus", "Quadricolpites",
  "Quadrocladus", "Radiosphaeroporella", "Rajkaella", "Raniganjia", "Ranunculacidites",
  "Rapanea", "Raphaelia", "Raskyella", "Rectangulina", "Reimannia",
  "Reimanniopsis", "Rellimia", "Renbernia", "Restioniidites", "Retiacolpites",
  "Retibrevitricolpites", "Retibrevitricolporites", "Reticulatosphaera", "Reticuloidosporites", "Reticulopteris",
  "Retidiporites", "Retimonocolpites", "Retipollenites", "Retispora", "Retistephanocolpites",
  "Retistephanoporites", "Retisyncolporites", "Retitrescolpites", "Retitricolpites", "Retitricolporites",
  "Retitriletes", "Retortistoma", "Rhabdotaenia", "Rhabdoxylon", "Rhacophyton",
  "Rhacopteris", "Rhetinangium", "Rhipidopsis", "Rhipogonum", "Rhizinigerites",
  "Rhizomopteris", "Rhodea", "Rhoipites", "Rhymokalon", "Rhynia",
  "Rhyniella", "Ricciopsis", "Rocella", "Rogalskaisporites", "Rousea",
  "Rubinella", "Ruehleostachys", "Ruffordiaspora", "Rugubivesiculites", "Russoella",
  "Sabalpollenites", "Salpingostoma", "Samaropsis", "Samlandia", "Santalacites",
  "Saportaea", "Saportanella", "Sarmatiella", "Saxosporis", "Scabramonoletes",
  "Scabrastephanocolpites", "Scabratriporites", "Schizolepis", "Schizopodium", "Schizopteris",
  "Schizosporis", "Schrankipollis", "Schutzia", "Sciadophyton", "Scleropteris",
  "Scolopendrites", "Scopus", "Scutum", "Selaginellites", "Senectotetradites",
  "Senipites", "Senna", "Senotheca", "Septorella", "Sequoiopsis",
  "Sequoites", "Serrulacaulis", "Setula", "Sewardia", "Sgrossoella",
  "Sheshukovia", "Shivacarpus", "Siderella", "Sigmopollis", "Siltaria",
  "Similiclypeina", "Singhia", "Sinoctenis", "Sinocylindra", "Sinophyllum",
  "Sofrepites", "Solenites", "Solenopitys", "Spanomera", "Spencerites",
  "Sphaeripollenites", "Sphaerostoma", "Sphenarion", "Sphenobaiera", "Sphenocyclopteridium",
  "Sphenophyllostachys", "Sphenophyllum", "Sphenopteridium", "Sphenopteris", "Sphondylophyton",
  "Spirellus", "Sporogonites", "Squama", "Srivastavapollenites", "Stacheoides",
  "Stachypteris", "Stamnostoma", "Stangerites", "Staplinisporites", "Stauropteris",
  "Steevesipollenites", "Stelastellara", "Stellatopollis", "Stenocarpus", "Stenokoleos",
  "Stenorhachis", "Stephanelytron", "Stephanocolpites", "Stephanogonia", "Stereisporites",
  "Stipitopteris", "Storgaardia", "Strelnikovia", "Striatopollis", "Striatricolporites",
  "Striomonosaccites", "Strobilites", "Sturiella", "Stylidium", "Styxisporites",
  "Subtifloria", "Sueria", "Svalbardia", "Swedenborgia", "Sylvia",
  "Syndemicolpites", "Syniopteris", "Szecladia", "Taeniocrada", "Taeniopteris",
  "Tanaidocarpidium", "Tantallosperma", "Taurocusporites", "Taxodiaceaepollenites", "Taxodiella",
  "Telangium", "Telephragmoxylon", "Tenua", "Tetracentronites", "Tetracolpites",
  "Tetracolporites", "Tetradium", "Tetrapollis", "Tetrastichia", "Tetraxylopteris",
  "Thalassocharis", "Thallites", "Thamnocladites", "Thecaspora", "Thinnfeldia",
  "Thinnfeldiella", "Thursophyton", "Tigrisporites", "Todisporites", "Tolmania",
  "Tomharrisia", "Tomiodendron", "Torreyites", "Translucentipollis", "Triatriopollenites",
  "Tricolpites", "Tricolporites", "Tricolporoidites", "Tricostium", "Tricranolepis",
  "Trifossapollenites", "Trigonomyelon", "Triletes", "Trilobosporites", "Triloboxylon",
  "Trinacria", "Triorites", "Triphyllopteris", "Triplanosporites", "Triporites",
  "Tristichia", "Trizygia", "Trochosiropsis", "Trudopollis", "Tuberculatosporites",
  "Tuberositriletes", "Tungussocarpus", "Tungussopteris", "Tyrmia", "Uesuguipollenites",
  "Ulmoideipites", "Ungdarella", "Uteria", "Uvaesporites", "Vardekloeftia",
  "Velosporites", "Verrucosisporites", "Verrustephanoporites", "Verrutricolpites", "Vertebraria",
  "Viracarpon", "Vitreisporites", "Volkheimerites", "Voltziaceaesporites", "Vulcanella",
  "Walchia", "Walchianthus", "Walchiostrobus", "Walkomiella", "Waltzispora",
  "Waputikia", "Wattieza", "Weichselia", "Weltrichia", "Wessexia",
  "Westersheimia", "Wexfordia", "Widdringtonites", "Wielandiella", "Williamsonia",
  "Williamsonianthus", "Williamsoniella", "Wingatea", "Wodehouseia", "Xenikoon",
  "Xenocladia", "Xenopteris", "Xenoxylon", "Xianella", "Xiphophoridium",
  "Xulinosprionites", "Yabeiella", "Yarravia", "Yavanna", "Yuguangia",
  "Zamiophyllum", "Zamites", "Zeilleropteris", "Zlivisporis", "Zosterophyllum",
  "Zygopteris"
)

ter_genera <- no_family[no_family$genus %in% terrestrial_genera,]
other_genera <- no_family[!no_family$genus %in% terrestrial_genera,]

terrestrial_plant <- rbind(terrestrial_plant, ter_genera)
other_plant_algae <- rbind(other_plant_algae, other_genera)
###############################################################################
#save the other plant algae as an occurrence
write.csv(other_plant_algae, "data/otherter_plant_algae_occ.csv", row.names = F)

################################################################################
#convert the terrestrial plant data into abundnace dat

# filter to known abundance units
terrestrial_plant_abun <- subset(terrestrial_plant, abund_unit!="")

#check the abundance units
table(terrestrial_plant_abun$abund_unit)

# filter to only count data     
terrestrial_plant_abun <- subset(terrestrial_plant_abun, abund_unit=="individuals" | abund_unit=="specimens")
terrestrial_plant_abun <- terrestrial_plant_abun[which(terrestrial_plant_abun$abund_value != ""),]

# transform abundances to numeric and round to integers
abund.p <- round(as.numeric(terrestrial_plant_abun$abund_value))

# merge with original data (for later checking)
terrestrial_plant_abun <- data.frame(terrestrial_plant_abun, abund.p)

# check sum of counts by collection
sums.p <- tapply(terrestrial_plant_abun$abund.p, terrestrial_plant_abun$collection_no, sum)

# maintain only those collections where the sum of specimens is at least 30
s.p <- names(sums.p[sums.p>29])

#subsetting with collections having at least 30 individuals 
terrestrial_plant_abun_1 <- subset(terrestrial_plant_abun, collection_no %in% s.p)

# maintain only collections with more than 2 species
specs.p <- table(terrestrial_plant_abun_1$collection_no)

#filter for having at least 3 species in the collection to consider it as an ecological communities 
species.p <- names(specs.p[specs.p>2])

#subsetting data so that each collection has more than 2 species 
terrestrial_plant_abun_2 <- subset(terrestrial_plant_abun_1, collection_no %in% species.p)

#check that data
#stages present
sort(unique(terrestrial_plant_abun_2$stg))
#Cambrian ones are rhodophyta and cyanobacteria
#remove the stae eight
terrestrial_plant_abun_2 <- terrestrial_plant_abun_2[which(terrestrial_plant_abun_2$stg != 8),]
#check others
levels(factor(terrestrial_plant_abun_2$class))

#remove the diatoms and coccolithophores
microfossils <- c("Bacillariophyceae","Coccolithophyceae")
terrestrial_plant_abun_2 <- terrestrial_plant_abun_2[!terrestrial_plant_abun_2$class %in% microfossils,]
sort(unique(terrestrial_plant_abun_2$stg))
################################################################################

#export for analyses

write.csv(terrestrial_plant_abun_2, "data/plant_abu.csv", row.names=F)
