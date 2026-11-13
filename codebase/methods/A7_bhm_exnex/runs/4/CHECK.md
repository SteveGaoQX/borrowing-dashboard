# Run 4: continuous ordinary BHM

64/64 matched-reference mean/SD checks pass. Three native variance assumptions differ: agreement among identical models is not claimed. This is a fixed-data implementation check, not repeated type-I-error/power simulation and not a normal EXNEX implementation.

|case|comparison|stratum|metric|actual|reference|difference|tolerance|pass|
|---|---|---|---|---|---|---|---|---|
|agreement|RBesT vs independent tau quadrature|1|mean|0.136636437611586|0.137823650053693|-0.00118721244210679|0.0021650330178354|TRUE|
|agreement|RBesT vs independent tau quadrature|1|sd|0.152684246070654|0.153070175762967|-0.000385929692313214|0.00213874954415894|TRUE|
|agreement|known_sigma_reference vs independent tau quadrature|1|mean|0.138721951436887|0.137823650053693|0.000898301383194133|0.00269348452785922|TRUE|
|agreement|known_sigma_reference vs independent tau quadrature|1|sd|0.153791009799201|0.153070175762967|0.000720834036234186|0.00167820771095352|TRUE|
|agreement|RBesT vs independent tau quadrature|2|mean|0.400766778632776|0.400511543477173|0.000255235155602496|0.00333668182402519|TRUE|
|agreement|RBesT vs independent tau quadrature|2|sd|0.188039182009303|0.188317034945179|-0.000277852935875372|0.00224922580280531|TRUE|
|agreement|known_sigma_reference vs independent tau quadrature|2|mean|0.403554763836046|0.400511543477173|0.00304322035887217|0.00563011812691287|TRUE|
|agreement|known_sigma_reference vs independent tau quadrature|2|sd|0.186431693847781|0.188317034945179|-0.00188534109739788|0.00238317224978567|TRUE|
|agreement|RBesT vs independent tau quadrature|3|mean|0.0863163701628584|0.0868283555911158|-0.000511985428257325|0.00237519982962553|TRUE|
|agreement|RBesT vs independent tau quadrature|3|sd|0.158433355421039|0.158114002251056|0.000319353169983411|0.00216670071323547|TRUE|
|agreement|known_sigma_reference vs independent tau quadrature|3|mean|0.0868394848802063|0.0868283555911158|1.11292890905695e-05|0.00327991316191913|TRUE|
|agreement|known_sigma_reference vs independent tau quadrature|3|sd|0.158798212927837|0.158114002251056|0.000684210676781427|0.00182376438273702|TRUE|
|agreement|RBesT vs independent tau quadrature|4|mean|0.0750090853155397|0.0762713783884428|-0.00126229307290308|0.0024265382215337|TRUE|
|agreement|RBesT vs independent tau quadrature|4|sd|0.15869385734947|0.159635880632751|-0.000942023283281773|0.00206883310572616|TRUE|
|agreement|known_sigma_reference vs independent tau quadrature|4|mean|0.0764811862656786|0.0762713783884428|0.000209807877235804|0.00345673684180605|TRUE|
|agreement|known_sigma_reference vs independent tau quadrature|4|sd|0.159638316983636|0.159635880632751|2.43635088498229e-06|0.00180756478637594|TRUE|
|agreement|hdbayes vs matched JAGS variance model|1|mean|0.132008770957148|0.133051340268262|-0.00104256931111349|0.00345166609160536|TRUE|
|agreement|hdbayes vs matched JAGS variance model|1|sd|0.152686641586759|0.152095548194981|0.000591093391777459|0.00274435579050543|TRUE|
|agreement|hdbayes vs matched JAGS variance model|2|mean|0.353007669500351|0.356784274912532|-0.00377660541218078|0.00829213299019995|TRUE|
|agreement|hdbayes vs matched JAGS variance model|2|sd|0.209200172522401|0.212135557403415|-0.00293538488101339|0.00380740744213454|TRUE|
|agreement|hdbayes vs matched JAGS variance model|3|mean|0.0817738243172593|0.0812790498320577|0.000494774485201604|0.00390241488506789|TRUE|
|agreement|hdbayes vs matched JAGS variance model|3|sd|0.147820186682497|0.147681797772944|0.000138388909553144|0.00256905755162336|TRUE|
|agreement|hdbayes vs matched JAGS variance model|4|mean|0.0812268371664508|0.0819199632948916|-0.00069312612844083|0.0042151756650142|TRUE|
|agreement|hdbayes vs matched JAGS variance model|4|sd|0.171227183059184|0.171872754031615|-0.00064557097243087|0.00321896567936631|TRUE|
|agreement|historicalborrow public NA auxiliary vs empty-column repair|1|mean|0.132594706482806|0.131277197166246|0.00131750931655963|0.00397668064751128|TRUE|
|agreement|historicalborrow public NA auxiliary vs empty-column repair|1|sd|0.150777072423269|0.150834090885054|-5.70184617851577e-05|0.00283851366173925|TRUE|
|agreement|historicalborrow public NA auxiliary vs empty-column repair|2|mean|0.356363916301289|0.359671494280649|-0.00330757797936004|0.0107124377066855|TRUE|
|agreement|historicalborrow public NA auxiliary vs empty-column repair|2|sd|0.20893644143148|0.21064929531486|-0.00171285388337961|0.0042524903312975|TRUE|
|agreement|historicalborrow public NA auxiliary vs empty-column repair|3|mean|0.0816426154455735|0.079971834217374|0.00167078122819952|0.00449398361553934|TRUE|
|agreement|historicalborrow public NA auxiliary vs empty-column repair|3|sd|0.146471837531368|0.146023698514858|0.000448139016509502|0.00272692919540904|TRUE|
|agreement|historicalborrow public NA auxiliary vs empty-column repair|4|mean|0.0822467776737628|0.0800582395607099|0.00218853811305283|0.00487965071919718|TRUE|
|agreement|historicalborrow public NA auxiliary vs empty-column repair|4|sd|0.169764179153949|0.169462430638876|0.000301748515073114|0.00335419566107656|TRUE|
|conflict|RBesT vs independent tau quadrature|1|mean|0.144832078354209|0.144578407077997|0.000253671276211759|0.00222437927761049|TRUE|
|conflict|RBesT vs independent tau quadrature|1|sd|0.178874931983061|0.178853853756889|2.10782261717557e-05|0.00250289234405999|TRUE|
|conflict|known_sigma_reference vs independent tau quadrature|1|mean|0.144637677270314|0.144578407077997|5.92701923169958e-05|0.00202604761601836|TRUE|
|conflict|known_sigma_reference vs independent tau quadrature|1|sd|0.179007019995934|0.178853853756889|0.000153166239044572|0.00134336101036789|TRUE|
|conflict|RBesT vs independent tau quadrature|2|mean|0.554072121847623|0.55419965368938|-0.0001275318417574|0.00219329572788693|TRUE|
|conflict|RBesT vs independent tau quadrature|2|sd|0.176186665090144|0.177042235684887|-0.000855570594742477|0.00255817956003473|TRUE|
|conflict|known_sigma_reference vs independent tau quadrature|2|mean|0.554589600830757|0.55419965368938|0.000389947141376856|0.00191633032131727|TRUE|
|conflict|known_sigma_reference vs independent tau quadrature|2|sd|0.17666582146914|0.177042235684887|-0.000376414215746385|0.00135612280483963|TRUE|
|conflict|RBesT vs independent tau quadrature|3|mean|0.0651977478316434|0.0650591120817845|0.000138635749858909|0.00224268401013225|TRUE|
|conflict|RBesT vs independent tau quadrature|3|sd|0.179979605469966|0.179688478377611|0.000291127092355042|0.00260142998926141|TRUE|
|conflict|known_sigma_reference vs independent tau quadrature|3|mean|0.0651461879592755|0.0650591120817845|8.70758774910441e-05|0.00206370648252638|TRUE|
|conflict|known_sigma_reference vs independent tau quadrature|3|sd|0.179506260586462|0.179688478377611|-0.000182217791149186|0.0013699880254282|TRUE|
|conflict|RBesT vs independent tau quadrature|4|mean|1.33799978590876|1.3371359109091|0.000863874999657677|0.0023624829925158|TRUE|
|conflict|RBesT vs independent tau quadrature|4|sd|0.185949628272579|0.185176868421264|0.000772759851315113|0.00265731917322943|TRUE|
|conflict|known_sigma_reference vs independent tau quadrature|4|mean|1.33717746732595|1.3371359109091|4.15564168463334e-05|0.00230063258889235|TRUE|
|conflict|known_sigma_reference vs independent tau quadrature|4|sd|0.184852239004683|0.185176868421264|-0.000324629416580791|0.00145463661572543|TRUE|
|conflict|hdbayes vs matched JAGS variance model|1|mean|0.146742207042992|0.147691237946685|-0.000949030903692832|0.00316679394779494|TRUE|
|conflict|hdbayes vs matched JAGS variance model|1|sd|0.185602624488472|0.184268692366872|0.00133393212159957|0.00295071502498729|TRUE|
|conflict|hdbayes vs matched JAGS variance model|2|mean|0.552888997109858|0.552208400969048|0.000680596140810508|0.0033972011068284|TRUE|
|conflict|hdbayes vs matched JAGS variance model|2|sd|0.20625626911098|0.205752192993827|0.000504076117152918|0.0032516251411378|TRUE|
|conflict|hdbayes vs matched JAGS variance model|3|mean|0.0620610534266592|0.06180800782572|0.000253045600939111|0.00298545393544543|TRUE|
|conflict|hdbayes vs matched JAGS variance model|3|sd|0.171404432719533|0.170545524014336|0.00085890870519667|0.0026282809913513|TRUE|
|conflict|hdbayes vs matched JAGS variance model|4|mean|1.30655883723929|1.30699059799292|-0.000431760753625055|0.00448175980025849|TRUE|
|conflict|hdbayes vs matched JAGS variance model|4|sd|0.221957928193382|0.222966146718774|-0.00100821852539246|0.0041210240053014|TRUE|
|conflict|historicalborrow public NA auxiliary vs empty-column repair|1|mean|0.146923770850656|0.145067658326982|0.00185611252367326|0.0029206437436881|TRUE|
|conflict|historicalborrow public NA auxiliary vs empty-column repair|1|sd|0.180825031699208|0.180541815755662|0.000283215943545856|0.00215265843144229|TRUE|
|conflict|historicalborrow public NA auxiliary vs empty-column repair|2|mean|0.552679944162561|0.55136629881425|0.00131364534831113|0.0031782439977871|TRUE|
|conflict|historicalborrow public NA auxiliary vs empty-column repair|2|sd|0.203134339169318|0.202559430118864|0.000574909050453432|0.002393790786765|TRUE|
|conflict|historicalborrow public NA auxiliary vs empty-column repair|3|mean|0.0598693685085383|0.062055095850778|-0.00218572734223971|0.00275933827449977|TRUE|
|conflict|historicalborrow public NA auxiliary vs empty-column repair|3|sd|0.167085615733118|0.168818239704211|-0.00173262397109367|0.00203354080606856|TRUE|
|conflict|historicalborrow public NA auxiliary vs empty-column repair|4|mean|1.31151197222723|1.30976479354001|0.00174717868722163|0.0043550695545417|TRUE|
|conflict|historicalborrow public NA auxiliary vs empty-column repair|4|sd|0.21828494652998|0.221154857211472|-0.00286991068149234|0.00363164073537443|TRUE|

See MODEL_MAPPING.md. The superseded hdbayes agreement fit had four divergences; the selected refined fit had zero, as did selected conflict. Native historicalborrow empty-design failure and rank warnings are retained.
