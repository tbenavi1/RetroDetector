#### The files of the libraries, record by record

What `provenance/scripts/library_compare.py` printed for the file from FlyBase, the two files of `bergmanlab/drosophila-transposons`, and the Dfam library of the main job. Sequences are compared with case ignored: **[ran]**

```
flybase	records 180	bases 798364	longest 13424	shortest 227	letters ACDGHKMNRSTWY
flybase	first headers: FBte0000104 | FBte0000109 | FBte0000003
repository_all	records 180	bases 798364	longest 13424	shortest 227	letters ACDGHKMNRSTWY
repository_all	first headers: FBte0000104 | FBte0000109 | FBte0000003
repository_dmel	records 127	bases 627652	longest 13424	shortest 372	letters ACDGHKMNRSTWY
repository_dmel	first headers: Tc3#DNA/Tc1-Mariner | 1731#LTR/Copia | mdg3#LTR/Gypsy
dfam	records 387	bases 1152773	longest 15681	shortest 52	letters ACGNT
dfam	first headers: ZAM_LTR DF000001525.3 | ZAM_I DF000001526.4 | XDMR_DM DF000001527.1
flybase and repository_all	same first word of the header 180	of them same sequence 180	sequences of flybase found in repository_all under any name 180	only in flybase 0	only in repository_all 0
flybase and repository_dmel	same first word of the header 0	of them same sequence 0	sequences of flybase found in repository_dmel under any name 127	only in flybase 53	only in repository_dmel 0
flybase and dfam	same first word of the header 0	of them same sequence 0	sequences of flybase found in dfam under any name 4	only in flybase 176	only in dfam 383
repository_all and repository_dmel	same first word of the header 0	of them same sequence 0	sequences of repository_all found in repository_dmel under any name 127	only in repository_all 53	only in repository_dmel 0
repository_all and dfam	same first word of the header 0	of them same sequence 0	sequences of repository_all found in dfam under any name 4	only in repository_all 176	only in dfam 383
repository_dmel and dfam	same first word of the header 6	of them same sequence 1	sequences of repository_dmel found in dfam under any name 4	only in repository_dmel 123	only in dfam 383
```

`introns/flybase/library.records.tsv` lists the 180 records with the name, type, and subtype that the GFF file of the repository gives them. 8 records have no line in the GFF file, and 127 have the same sequence as a record of the *D. melanogaster* file. By `type`: LTR 60, ? 53, LINE 36, DNA 22, . 8, RC 1. **[ran]**

#### One row per intron against the FlyBase set, list `run004`: 32 introns (`introns/flybase/run004.a4.at_ref.elements.tsv`)

| Intron | Genes | Length | `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `best_target_spanned` | `best_target_identity` | `best_target_identity_with_gaps` | Widest element | `widest_target_spanned` | `covered_90_by_one_target` | `spanned_90_by_one_target` | `other_targets` | Dfam: best record | Dfam: `best_target_covered` | Dfam: `covered_90_by_one_target` | One other intron: `covered_90_by_one_target` |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `NC_004354.4:1033402-1040981` | su(w[a]) | 7580 | 0.9980 | `FBte0000007` (Dmel\412) | 7565 | 0.9980 | 0.9993 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8627 | no | yes |
| `NC_004354.4:1033408-1040986` | su(w[a]) | 7579 | 0.9984 | `FBte0000007` (Dmel\412) | 7567 | 0.9984 | 0.9997 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9997 | yes | yes | . | `DM412_I` | 0.8628 | no | yes |
| `NC_004354.4:1737164-1746273` | Scgdelta | 9110 | 0.9978 | `FBte0000100` (Dmel\roo) | 9090 | 0.9978 | 0.9997 | 0.9976 | 0.9956 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9056 | yes | yes |
| `NC_004354.4:10267358-10276454` | alpha-Man-Ia | 9097 | 0.9993 | `FBte0000100` (Dmel\roo) | 9091 | 0.9993 | 0.9995 | 0.9981 | 0.9978 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NC_004354.4:10348855-10356366` | l(1)G0289 | 7512 | 0.9996 | `FBte0000333` (Dmel\springer) | 7508 | 0.9995 | 0.9996 | 0.9971 | 0.9929 | `FBte0000333` (Dmel\springer) | 0.9996 | yes | yes | `FBte000XXXX` (gypsy1#LTR/Gypsy):0.91, `FBte0001030` (Dmel\gypsy3):0.72 | `Springer_I` | 0.8919 | no | no |
| `NC_004354.4:15034141-15041615` | be | 7475 | 0.9787 | `FBte0000692` (Dmel\rover) | 7316 | 0.9787 | 0.9992 | 0.9995 | 0.9807 | `FBte0000692` (Dmel\rover) | 0.9992 | yes | yes | . | `Rover_DM_I` | 0.9011 | yes | no |
| `NC_004354.4:17195254-17200286` | baz | 5033 | 0.9992 | `FBte0000660` (Dmel\flea) | 5029 | 0.9992 | 0.9992 | 0.9973 | 0.9944 | `FBte0000660` (Dmel\flea) | 0.9992 | yes | yes | . | `Blastopia_I` | 0.8895 | no | no |
| `NC_004354.4:19136606-19143472` | RhoGAP18B | 6867 | 0.9984 | `FBte0000007` (Dmel\412) | 6856 | 0.9984 | 0.9993 | 0.9972 | 0.9064 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8586 | no | yes |
| `NT_033779.5:347937-355383` | Plc21C | 7447 | 0.9950 | `FBte0000279` (Dmel\blood) | 7410 | 0.9950 | 0.9995 | 0.9984 | 0.9902 | `FBte0000279` (Dmel\blood) | 0.9995 | yes | yes | . | `Blood_I` | 0.8879 | no | no |
| `NT_033779.5:6426912-6445118` | Acox3 | 18207 | 0.9983 | `FBte0000100` (Dmel\roo) | 18176 | 0.9983 | 0.9997 | 0.9974 | 0.9955 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9058 | yes | yes |
| `NT_033779.5:10862902-10864461` | lncRNA:CR43807 | 1560 | 0.9821 | `FBte0000603` (Dmel\Rt1b) | 1532 | 0.9821 | 0.9821 | 0.9993 | 0.9993 | `FBte0000603` (Dmel\Rt1b) | 0.9821 | yes | yes | . | `DMRT1B` | 0.9788 | yes | no |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | 7819 | 0.9996 | `FBte0000179` (Dmel\Tirant) | 7816 | 0.9996 | 0.9997 | 0.9995 | 0.9238 | `FBte0000179` (Dmel\Tirant) | 0.9997 | yes | yes | . | `Tirant_I` | 0.8924 | no | no |
| `NT_033778.4:7608458-7613608` | HisT | 5151 | 0.9965 | `FBte0000133` (Dmel\I-element) | 5132 | 0.9963 | 0.9965 | 0.9988 | 0.9984 | `FBte0000133` (Dmel\I-element) | 0.9965 | yes | yes | `FBte0000242` (Dtei\I-element):0.95 | `I_DM` | 0.9977 | yes | yes |
| `NT_033778.4:12789350-12797654` | asRNA:CR45137 | 8305 | 0.9980 | `FBte0000100` (Dmel\roo) | 8288 | 0.9980 | 1.0000 | 0.9979 | 0.9156 | `FBte0000100` (Dmel\roo) | 1.0000 | yes | yes | . | `Roo_I` | 0.8968 | no | yes |
| `NT_033778.4:14497445-14498557` | Cpsf160 | 1113 | 0.8805 | `FBte0000559` (Dmel\1360) | 980 | 0.8805 | 0.8832 | 0.9582 | 0.9197 | `FBte0000559` (Dmel\1360) | 0.8832 | no | no | . | `ProtoP_A` | 0.9919 | yes | no |
| `NT_033778.4:23529627-23537148` | bw | 7522 | 0.9971 | `FBte0000007` (Dmel\412) | 7500 | 0.9971 | 0.9996 | 0.9979 | 0.9803 | `FBte0000007` (Dmel\412) | 0.9996 | yes | yes | . | `DM412_I` | 0.8693 | no | yes |
| `NT_033778.4:24177292-24184722` | Nop60B | 7431 | 0.9988 | `FBte0000007` (Dmel\412) | 7422 | 0.9988 | 0.9995 | 0.9977 | 0.9727 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8697 | no | yes |
| `NT_033778.4:24763666-24765588` | CG3894 | 1923 | 0.9958 | `FBte0000800` (Dmel\G2) | 1915 | 0.9958 | 0.9974 | 0.9937 | 0.9922 | `FBte0000800` (Dmel\G2) | 0.9974 | yes | yes | . | `G2_DM` | 0.9932 | yes | yes |
| `NT_037436.4:7916885-7926002` | syd | 9118 | 0.9961 | `FBte0000100` (Dmel\roo) | 9082 | 0.9961 | 0.9996 | 0.9979 | 0.9935 | `FBte0000100` (Dmel\roo) | 0.9996 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:9076979-9084485` | teq | 7507 | 0.9993 | `FBte0000007` (Dmel\412) | 7502 | 0.9993 | 0.9995 | 0.9985 | 0.9908 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8625 | no | yes |
| `NT_037436.4:9130609-9134316` | bol | 3708 | 1.0000 | `FBte0000007` (Dmel\412) | 3708 | 1.0000 | 1.0000 | 0.9979 | 0.9950 | `FBte0000007` (Dmel\412) | 1.0000 | yes | yes | . | `DM412_I` | 0.8633 | no | yes |
| `NT_037436.4:11564833-11572404` | CG33267 | 7572 | 0.9991 | `FBte0000007` (Dmel\412) | 7565 | 0.9991 | 0.9995 | 0.9970 | 0.9962 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8634 | no | yes |
| `NT_037436.4:13525211-13532953` | bru3 | 7743 | 0.9978 | `FBte0000100` (Dmel\roo) | 7726 | 0.9978 | 0.9994 | 0.9966 | 0.8586 | `FBte0000100` (Dmel\roo) | 0.9994 | yes | yes | . | `Roo_I` | 0.8888 | no | yes |
| `NT_037436.4:16945780-16954879` | Obp73a | 9100 | 0.9992 | `FBte0000100` (Dmel\roo) | 9093 | 0.9992 | 0.9995 | 0.9986 | 0.9982 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NT_037436.4:21306199-21315305` | Pc | 9107 | 0.9977 | `FBte0000100` (Dmel\roo) | 9086 | 0.9977 | 0.9993 | 0.9969 | 0.9947 | `FBte0000100` (Dmel\roo) | 0.9993 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:22866035-22867115` | CG33170 | 1081 | 0.9889 | `FBte0000341` (Dmel\Doc) | 1069 | 0.9889 | 0.9935 | 0.9991 | 0.9944 | `FBte0000341` (Dmel\Doc) | 0.9935 | yes | yes | . | `DOC` | 0.9898 | yes | no |
| `NT_033777.3:8101814-8104845` | CG7900 | 3032 | 0.9987 | `FBte0000800` (Dmel\G2) | 3028 | 0.9987 | 0.9997 | 0.9974 | 0.9964 | `FBte0000800` (Dmel\G2) | 0.9997 | yes | yes | . | `G2_DM` | 0.9987 | yes | no |
| `NT_033777.3:10255427-10260813` | Sirt6 | 5387 | 0.9955 | `FBte0000133` (Dmel\I-element) | 5361 | 0.9952 | 0.9955 | 0.9983 | 0.9978 | `FBte0000133` (Dmel\I-element) | 0.9955 | yes | yes | `FBte0000242` (Dtei\I-element):0.96 | `I_DM` | 0.9954 | yes | yes |
| `NT_033777.3:21761178-21768516` | CG42335 | 7339 | 0.9984 | `FBte0000015` (Dmel\mdg1) | 7327 | 0.9984 | 0.9993 | 0.9901 | 0.9713 | `FBte0000015` (Dmel\mdg1) | 0.9993 | yes | yes | . | `MDG1_I` | 0.8787 | no | no |
| `NT_033777.3:23851113-23858726` | CG34355 | 7614 | 0.9873 | `FBte0000918` (Dmel\opus) | 7517 | 0.9873 | 0.9995 | 0.9991 | 0.9876 | `FBte0000918` (Dmel\opus) | 0.9995 | yes | yes | . | `Nomad_I` | 0.8634 | no | no |
| `NT_033777.3:25832743-25841871` | alpha4GT2 | 9129 | 0.9957 | `FBte0000100` (Dmel\roo) | 9090 | 0.9957 | 0.9995 | 0.9980 | 0.9943 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9036 | yes | yes |
| `NT_033777.3:29738315-29739728` | Gnpnat | 1414 | 0.9943 | `FBte0000154` (Dmel\hobo) | 1406 | 0.9943 | 0.9943 | 1.0000 | 0.4752 | `FBte0000154` (Dmel\hobo) | 0.9943 | yes | yes | . | `hobo` | 0.9943 | yes | no |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `run004`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 15 | 16 | 31 |
| `no` | 1 | 0 | 1 |
| total | 16 | 16 | 32 |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `run004`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 20 | 11 | 31 |
| `no` | 0 | 1 | 1 |
| total | 20 | 12 | 32 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `run004`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 15 | 16 | 31 |
| `no` | 1 | 0 | 1 |
| total | 16 | 16 | 32 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `run004`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 20 | 11 | 31 |
| `no` | 0 | 1 | 1 |
| total | 20 | 12 | 32 |

##### Best element of each intron in the FlyBase set, list `run004`

| Best element | Type and subtype (GFF file) | Length of the record | Introns | `covered_90_by_one_target` `yes` | Lowest and highest `best_target_identity_with_gaps` |
|---|---|---:|---:|---:|---|
| `FBte0000100` (Dmel\roo) | LTR Bel-Pao | 9092 | 9 | 9 | 0.8586 to 0.9982 |
| `FBte0000007` (Dmel\412) | LTR Gypsy | 7567 | 8 | 8 | 0.9064 to 0.9962 |
| `FBte0000133` (Dmel\I-element) | LINE I | 5371 | 2 | 2 | 0.9978 to 0.9984 |
| `FBte0000800` (Dmel\G2) | LINE Jockey | 3102 | 2 | 2 | 0.9922 to 0.9964 |
| `FBte0000015` (Dmel\mdg1) | LTR Gypsy | 7480 | 1 | 1 | 0.9713 to 0.9713 |
| `FBte0000154` (Dmel\hobo) | DNA hAT | 2959 | 1 | 1 | 0.4752 to 0.4752 |
| `FBte0000179` (Dmel\Tirant) | LTR Gypsy | 8526 | 1 | 1 | 0.9238 to 0.9238 |
| `FBte0000279` (Dmel\blood) | LTR Gypsy | 7410 | 1 | 1 | 0.9902 to 0.9902 |
| `FBte0000333` (Dmel\springer) | LTR Gypsy | 7546 | 1 | 1 | 0.9929 to 0.9929 |
| `FBte0000341` (Dmel\Doc) | LINE Jockey | 4725 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000559` (Dmel\1360) | DNA P | 3409 | 1 | 0 | 0.9197 to 0.9197 |
| `FBte0000603` (Dmel\Rt1b) | LINE R1 | 5171 | 1 | 1 | 0.9993 to 0.9993 |
| `FBte0000660` (Dmel\flea) | LTR Gypsy | 5034 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000692` (Dmel\rover) | LTR Gypsy | 7318 | 1 | 1 | 0.9807 to 0.9807 |
| `FBte0000918` (Dmel\opus) | LTR Gypsy | 7521 | 1 | 1 | 0.9876 to 0.9876 |

#### One row per intron against the FlyBase set, list `k11_w3`: 32 introns (`introns/flybase/k11_w3.a4.at_ref.elements.tsv`)

| Intron | Genes | Length | `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `best_target_spanned` | `best_target_identity` | `best_target_identity_with_gaps` | Widest element | `widest_target_spanned` | `covered_90_by_one_target` | `spanned_90_by_one_target` | `other_targets` | Dfam: best record | Dfam: `best_target_covered` | Dfam: `covered_90_by_one_target` | One other intron: `covered_90_by_one_target` |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `NC_004354.4:1033402-1040981` | su(w[a]) | 7580 | 0.9980 | `FBte0000007` (Dmel\412) | 7565 | 0.9980 | 0.9993 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8627 | no | yes |
| `NC_004354.4:1033408-1040986` | su(w[a]) | 7579 | 0.9984 | `FBte0000007` (Dmel\412) | 7567 | 0.9984 | 0.9997 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9997 | yes | yes | . | `DM412_I` | 0.8628 | no | yes |
| `NC_004354.4:1737164-1746273` | Scgdelta | 9110 | 0.9978 | `FBte0000100` (Dmel\roo) | 9090 | 0.9978 | 0.9997 | 0.9976 | 0.9956 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9056 | yes | yes |
| `NC_004354.4:10267358-10276454` | alpha-Man-Ia | 9097 | 0.9993 | `FBte0000100` (Dmel\roo) | 9091 | 0.9993 | 0.9995 | 0.9981 | 0.9978 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NC_004354.4:10348855-10356366` | l(1)G0289 | 7512 | 0.9996 | `FBte0000333` (Dmel\springer) | 7508 | 0.9995 | 0.9996 | 0.9971 | 0.9929 | `FBte0000333` (Dmel\springer) | 0.9996 | yes | yes | `FBte000XXXX` (gypsy1#LTR/Gypsy):0.91, `FBte0001030` (Dmel\gypsy3):0.72 | `Springer_I` | 0.8919 | no | no |
| `NC_004354.4:15034141-15041615` | be | 7475 | 0.9787 | `FBte0000692` (Dmel\rover) | 7316 | 0.9787 | 0.9992 | 0.9995 | 0.9807 | `FBte0000692` (Dmel\rover) | 0.9992 | yes | yes | . | `Rover_DM_I` | 0.9011 | yes | no |
| `NC_004354.4:17195254-17200286` | baz | 5033 | 0.9992 | `FBte0000660` (Dmel\flea) | 5029 | 0.9992 | 0.9992 | 0.9973 | 0.9944 | `FBte0000660` (Dmel\flea) | 0.9992 | yes | yes | . | `Blastopia_I` | 0.8895 | no | no |
| `NC_004354.4:19136606-19143472` | RhoGAP18B | 6867 | 0.9984 | `FBte0000007` (Dmel\412) | 6856 | 0.9984 | 0.9993 | 0.9972 | 0.9064 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8586 | no | yes |
| `NT_033779.5:347937-355383` | Plc21C | 7447 | 0.9950 | `FBte0000279` (Dmel\blood) | 7410 | 0.9950 | 0.9995 | 0.9984 | 0.9902 | `FBte0000279` (Dmel\blood) | 0.9995 | yes | yes | . | `Blood_I` | 0.8879 | no | no |
| `NT_033779.5:6426912-6445118` | Acox3 | 18207 | 0.9983 | `FBte0000100` (Dmel\roo) | 18176 | 0.9983 | 0.9997 | 0.9974 | 0.9955 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9058 | yes | yes |
| `NT_033779.5:10862902-10864461` | lncRNA:CR43807 | 1560 | 0.9821 | `FBte0000603` (Dmel\Rt1b) | 1532 | 0.9821 | 0.9821 | 0.9993 | 0.9993 | `FBte0000603` (Dmel\Rt1b) | 0.9821 | yes | yes | . | `DMRT1B` | 0.9788 | yes | no |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | 7819 | 0.9996 | `FBte0000179` (Dmel\Tirant) | 7816 | 0.9996 | 0.9997 | 0.9995 | 0.9238 | `FBte0000179` (Dmel\Tirant) | 0.9997 | yes | yes | . | `Tirant_I` | 0.8924 | no | no |
| `NT_033778.4:7608458-7613608` | HisT | 5151 | 0.9965 | `FBte0000133` (Dmel\I-element) | 5132 | 0.9963 | 0.9965 | 0.9988 | 0.9984 | `FBte0000133` (Dmel\I-element) | 0.9965 | yes | yes | `FBte0000242` (Dtei\I-element):0.95 | `I_DM` | 0.9977 | yes | yes |
| `NT_033778.4:12789350-12797654` | asRNA:CR45137 | 8305 | 0.9980 | `FBte0000100` (Dmel\roo) | 8288 | 0.9980 | 1.0000 | 0.9979 | 0.9156 | `FBte0000100` (Dmel\roo) | 1.0000 | yes | yes | . | `Roo_I` | 0.8968 | no | yes |
| `NT_033778.4:14497445-14498557` | Cpsf160 | 1113 | 0.8805 | `FBte0000559` (Dmel\1360) | 980 | 0.8805 | 0.8832 | 0.9582 | 0.9197 | `FBte0000559` (Dmel\1360) | 0.8832 | no | no | . | `ProtoP_A` | 0.9919 | yes | no |
| `NT_033778.4:23529627-23537148` | bw | 7522 | 0.9971 | `FBte0000007` (Dmel\412) | 7500 | 0.9971 | 0.9996 | 0.9979 | 0.9803 | `FBte0000007` (Dmel\412) | 0.9996 | yes | yes | . | `DM412_I` | 0.8693 | no | yes |
| `NT_033778.4:24177292-24184722` | Nop60B | 7431 | 0.9988 | `FBte0000007` (Dmel\412) | 7422 | 0.9988 | 0.9995 | 0.9977 | 0.9727 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8697 | no | yes |
| `NT_033778.4:24763666-24765588` | CG3894 | 1923 | 0.9958 | `FBte0000800` (Dmel\G2) | 1915 | 0.9958 | 0.9974 | 0.9937 | 0.9922 | `FBte0000800` (Dmel\G2) | 0.9974 | yes | yes | . | `G2_DM` | 0.9932 | yes | yes |
| `NT_037436.4:7916885-7926002` | syd | 9118 | 0.9961 | `FBte0000100` (Dmel\roo) | 9082 | 0.9961 | 0.9996 | 0.9979 | 0.9935 | `FBte0000100` (Dmel\roo) | 0.9996 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:9076979-9084485` | teq | 7507 | 0.9993 | `FBte0000007` (Dmel\412) | 7502 | 0.9993 | 0.9995 | 0.9985 | 0.9908 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8625 | no | yes |
| `NT_037436.4:9130609-9134316` | bol | 3708 | 1.0000 | `FBte0000007` (Dmel\412) | 3708 | 1.0000 | 1.0000 | 0.9979 | 0.9950 | `FBte0000007` (Dmel\412) | 1.0000 | yes | yes | . | `DM412_I` | 0.8633 | no | yes |
| `NT_037436.4:11564833-11572404` | CG33267 | 7572 | 0.9991 | `FBte0000007` (Dmel\412) | 7565 | 0.9991 | 0.9995 | 0.9970 | 0.9962 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8634 | no | yes |
| `NT_037436.4:13525211-13532953` | bru3 | 7743 | 0.9978 | `FBte0000100` (Dmel\roo) | 7726 | 0.9978 | 0.9994 | 0.9966 | 0.8586 | `FBte0000100` (Dmel\roo) | 0.9994 | yes | yes | . | `Roo_I` | 0.8888 | no | yes |
| `NT_037436.4:16945780-16954879` | Obp73a | 9100 | 0.9992 | `FBte0000100` (Dmel\roo) | 9093 | 0.9992 | 0.9995 | 0.9986 | 0.9982 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NT_037436.4:21306199-21315305` | Pc | 9107 | 0.9977 | `FBte0000100` (Dmel\roo) | 9086 | 0.9977 | 0.9993 | 0.9969 | 0.9947 | `FBte0000100` (Dmel\roo) | 0.9993 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:22866035-22867115` | CG33170 | 1081 | 0.9889 | `FBte0000341` (Dmel\Doc) | 1069 | 0.9889 | 0.9935 | 0.9991 | 0.9944 | `FBte0000341` (Dmel\Doc) | 0.9935 | yes | yes | . | `DOC` | 0.9898 | yes | no |
| `NT_033777.3:8101814-8104845` | CG7900 | 3032 | 0.9987 | `FBte0000800` (Dmel\G2) | 3028 | 0.9987 | 0.9997 | 0.9974 | 0.9964 | `FBte0000800` (Dmel\G2) | 0.9997 | yes | yes | . | `G2_DM` | 0.9987 | yes | no |
| `NT_033777.3:10255427-10260813` | Sirt6 | 5387 | 0.9955 | `FBte0000133` (Dmel\I-element) | 5361 | 0.9952 | 0.9955 | 0.9983 | 0.9978 | `FBte0000133` (Dmel\I-element) | 0.9955 | yes | yes | `FBte0000242` (Dtei\I-element):0.96 | `I_DM` | 0.9954 | yes | yes |
| `NT_033777.3:21761178-21768516` | CG42335 | 7339 | 0.9984 | `FBte0000015` (Dmel\mdg1) | 7327 | 0.9984 | 0.9993 | 0.9901 | 0.9713 | `FBte0000015` (Dmel\mdg1) | 0.9993 | yes | yes | . | `MDG1_I` | 0.8787 | no | no |
| `NT_033777.3:23851113-23858726` | CG34355 | 7614 | 0.9873 | `FBte0000918` (Dmel\opus) | 7517 | 0.9873 | 0.9995 | 0.9991 | 0.9876 | `FBte0000918` (Dmel\opus) | 0.9995 | yes | yes | . | `Nomad_I` | 0.8634 | no | no |
| `NT_033777.3:25832743-25841871` | alpha4GT2 | 9129 | 0.9957 | `FBte0000100` (Dmel\roo) | 9090 | 0.9957 | 0.9995 | 0.9980 | 0.9943 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9036 | yes | yes |
| `NT_033777.3:29738315-29739728` | Gnpnat | 1414 | 0.9943 | `FBte0000154` (Dmel\hobo) | 1406 | 0.9943 | 0.9943 | 1.0000 | 0.4752 | `FBte0000154` (Dmel\hobo) | 0.9943 | yes | yes | . | `hobo` | 0.9943 | yes | no |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `k11_w3`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 15 | 16 | 31 |
| `no` | 1 | 0 | 1 |
| total | 16 | 16 | 32 |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `k11_w3`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 20 | 11 | 31 |
| `no` | 0 | 1 | 1 |
| total | 20 | 12 | 32 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `k11_w3`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 15 | 16 | 31 |
| `no` | 1 | 0 | 1 |
| total | 16 | 16 | 32 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `k11_w3`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 20 | 11 | 31 |
| `no` | 0 | 1 | 1 |
| total | 20 | 12 | 32 |

##### Best element of each intron in the FlyBase set, list `k11_w3`

| Best element | Type and subtype (GFF file) | Length of the record | Introns | `covered_90_by_one_target` `yes` | Lowest and highest `best_target_identity_with_gaps` |
|---|---|---:|---:|---:|---|
| `FBte0000100` (Dmel\roo) | LTR Bel-Pao | 9092 | 9 | 9 | 0.8586 to 0.9982 |
| `FBte0000007` (Dmel\412) | LTR Gypsy | 7567 | 8 | 8 | 0.9064 to 0.9962 |
| `FBte0000133` (Dmel\I-element) | LINE I | 5371 | 2 | 2 | 0.9978 to 0.9984 |
| `FBte0000800` (Dmel\G2) | LINE Jockey | 3102 | 2 | 2 | 0.9922 to 0.9964 |
| `FBte0000015` (Dmel\mdg1) | LTR Gypsy | 7480 | 1 | 1 | 0.9713 to 0.9713 |
| `FBte0000154` (Dmel\hobo) | DNA hAT | 2959 | 1 | 1 | 0.4752 to 0.4752 |
| `FBte0000179` (Dmel\Tirant) | LTR Gypsy | 8526 | 1 | 1 | 0.9238 to 0.9238 |
| `FBte0000279` (Dmel\blood) | LTR Gypsy | 7410 | 1 | 1 | 0.9902 to 0.9902 |
| `FBte0000333` (Dmel\springer) | LTR Gypsy | 7546 | 1 | 1 | 0.9929 to 0.9929 |
| `FBte0000341` (Dmel\Doc) | LINE Jockey | 4725 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000559` (Dmel\1360) | DNA P | 3409 | 1 | 0 | 0.9197 to 0.9197 |
| `FBte0000603` (Dmel\Rt1b) | LINE R1 | 5171 | 1 | 1 | 0.9993 to 0.9993 |
| `FBte0000660` (Dmel\flea) | LTR Gypsy | 5034 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000692` (Dmel\rover) | LTR Gypsy | 7318 | 1 | 1 | 0.9807 to 0.9807 |
| `FBte0000918` (Dmel\opus) | LTR Gypsy | 7521 | 1 | 1 | 0.9876 to 0.9876 |

#### One row per intron against the FlyBase set, list `k13_w5`: 33 introns (`introns/flybase/k13_w5.a4.at_ref.elements.tsv`)

| Intron | Genes | Length | `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `best_target_spanned` | `best_target_identity` | `best_target_identity_with_gaps` | Widest element | `widest_target_spanned` | `covered_90_by_one_target` | `spanned_90_by_one_target` | `other_targets` | Dfam: best record | Dfam: `best_target_covered` | Dfam: `covered_90_by_one_target` | One other intron: `covered_90_by_one_target` |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `NC_004354.4:1033402-1040981` | su(w[a]) | 7580 | 0.9980 | `FBte0000007` (Dmel\412) | 7565 | 0.9980 | 0.9993 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8627 | no | yes |
| `NC_004354.4:1033408-1040986` | su(w[a]) | 7579 | 0.9984 | `FBte0000007` (Dmel\412) | 7567 | 0.9984 | 0.9997 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9997 | yes | yes | . | `DM412_I` | 0.8628 | no | yes |
| `NC_004354.4:1737164-1746273` | Scgdelta | 9110 | 0.9978 | `FBte0000100` (Dmel\roo) | 9090 | 0.9978 | 0.9997 | 0.9976 | 0.9956 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9056 | yes | yes |
| `NC_004354.4:10267358-10276454` | alpha-Man-Ia | 9097 | 0.9993 | `FBte0000100` (Dmel\roo) | 9091 | 0.9993 | 0.9995 | 0.9981 | 0.9978 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NC_004354.4:10348855-10356366` | l(1)G0289 | 7512 | 0.9996 | `FBte0000333` (Dmel\springer) | 7508 | 0.9995 | 0.9996 | 0.9971 | 0.9929 | `FBte0000333` (Dmel\springer) | 0.9996 | yes | yes | `FBte000XXXX` (gypsy1#LTR/Gypsy):0.91, `FBte0001030` (Dmel\gypsy3):0.72 | `Springer_I` | 0.8919 | no | no |
| `NC_004354.4:15034141-15041615` | be | 7475 | 0.9787 | `FBte0000692` (Dmel\rover) | 7316 | 0.9787 | 0.9992 | 0.9995 | 0.9807 | `FBte0000692` (Dmel\rover) | 0.9992 | yes | yes | . | `Rover_DM_I` | 0.9011 | yes | no |
| `NC_004354.4:17195254-17200286` | baz | 5033 | 0.9992 | `FBte0000660` (Dmel\flea) | 5029 | 0.9992 | 0.9992 | 0.9973 | 0.9944 | `FBte0000660` (Dmel\flea) | 0.9992 | yes | yes | . | `Blastopia_I` | 0.8895 | no | no |
| `NC_004354.4:19136606-19143472` | RhoGAP18B | 6867 | 0.9984 | `FBte0000007` (Dmel\412) | 6856 | 0.9984 | 0.9993 | 0.9972 | 0.9064 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8586 | no | yes |
| `NT_033779.5:347937-355383` | Plc21C | 7447 | 0.9950 | `FBte0000279` (Dmel\blood) | 7410 | 0.9950 | 0.9995 | 0.9984 | 0.9902 | `FBte0000279` (Dmel\blood) | 0.9995 | yes | yes | . | `Blood_I` | 0.8879 | no | no |
| `NT_033779.5:6426912-6445118` | Acox3 | 18207 | 0.9983 | `FBte0000100` (Dmel\roo) | 18176 | 0.9983 | 0.9997 | 0.9974 | 0.9955 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9058 | yes | yes |
| `NT_033779.5:10862902-10864461` | lncRNA:CR43807 | 1560 | 0.9821 | `FBte0000603` (Dmel\Rt1b) | 1532 | 0.9821 | 0.9821 | 0.9993 | 0.9993 | `FBte0000603` (Dmel\Rt1b) | 0.9821 | yes | yes | . | `DMRT1B` | 0.9788 | yes | no |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | 7819 | 0.9996 | `FBte0000179` (Dmel\Tirant) | 7816 | 0.9996 | 0.9997 | 0.9995 | 0.9238 | `FBte0000179` (Dmel\Tirant) | 0.9997 | yes | yes | . | `Tirant_I` | 0.8924 | no | no |
| `NT_033779.5:21981737-21990848` | CG2528 | 9112 | 0.9976 | `FBte0000100` (Dmel\roo) | 9090 | 0.9976 | 0.9993 | 0.9977 | 0.9958 | `FBte0000100` (Dmel\roo) | 0.9993 | yes | yes | . | `Roo_I` | 0.9053 | yes | yes |
| `NT_033778.4:7608458-7613608` | HisT | 5151 | 0.9965 | `FBte0000133` (Dmel\I-element) | 5132 | 0.9963 | 0.9965 | 0.9988 | 0.9984 | `FBte0000133` (Dmel\I-element) | 0.9965 | yes | yes | `FBte0000242` (Dtei\I-element):0.95 | `I_DM` | 0.9977 | yes | yes |
| `NT_033778.4:12789350-12797654` | asRNA:CR45137 | 8305 | 0.9980 | `FBte0000100` (Dmel\roo) | 8288 | 0.9980 | 1.0000 | 0.9979 | 0.9156 | `FBte0000100` (Dmel\roo) | 1.0000 | yes | yes | . | `Roo_I` | 0.8968 | no | yes |
| `NT_033778.4:14497445-14498557` | Cpsf160 | 1113 | 0.8805 | `FBte0000559` (Dmel\1360) | 980 | 0.8805 | 0.8832 | 0.9582 | 0.9197 | `FBte0000559` (Dmel\1360) | 0.8832 | no | no | . | `ProtoP_A` | 0.9919 | yes | no |
| `NT_033778.4:23529627-23537148` | bw | 7522 | 0.9971 | `FBte0000007` (Dmel\412) | 7500 | 0.9971 | 0.9996 | 0.9979 | 0.9803 | `FBte0000007` (Dmel\412) | 0.9996 | yes | yes | . | `DM412_I` | 0.8693 | no | yes |
| `NT_033778.4:24177292-24184722` | Nop60B | 7431 | 0.9988 | `FBte0000007` (Dmel\412) | 7422 | 0.9988 | 0.9995 | 0.9977 | 0.9727 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8697 | no | yes |
| `NT_033778.4:24763666-24765588` | CG3894 | 1923 | 0.9958 | `FBte0000800` (Dmel\G2) | 1915 | 0.9958 | 0.9974 | 0.9937 | 0.9922 | `FBte0000800` (Dmel\G2) | 0.9974 | yes | yes | . | `G2_DM` | 0.9932 | yes | yes |
| `NT_037436.4:7916885-7926002` | syd | 9118 | 0.9961 | `FBte0000100` (Dmel\roo) | 9082 | 0.9961 | 0.9996 | 0.9979 | 0.9935 | `FBte0000100` (Dmel\roo) | 0.9996 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:9076979-9084485` | teq | 7507 | 0.9993 | `FBte0000007` (Dmel\412) | 7502 | 0.9993 | 0.9995 | 0.9985 | 0.9908 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8625 | no | yes |
| `NT_037436.4:9130609-9134316` | bol | 3708 | 1.0000 | `FBte0000007` (Dmel\412) | 3708 | 1.0000 | 1.0000 | 0.9979 | 0.9950 | `FBte0000007` (Dmel\412) | 1.0000 | yes | yes | . | `DM412_I` | 0.8633 | no | yes |
| `NT_037436.4:11564833-11572404` | CG33267 | 7572 | 0.9991 | `FBte0000007` (Dmel\412) | 7565 | 0.9991 | 0.9995 | 0.9970 | 0.9962 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8634 | no | yes |
| `NT_037436.4:13525211-13532953` | bru3 | 7743 | 0.9978 | `FBte0000100` (Dmel\roo) | 7726 | 0.9978 | 0.9994 | 0.9966 | 0.8586 | `FBte0000100` (Dmel\roo) | 0.9994 | yes | yes | . | `Roo_I` | 0.8888 | no | yes |
| `NT_037436.4:16945780-16954879` | Obp73a | 9100 | 0.9992 | `FBte0000100` (Dmel\roo) | 9093 | 0.9992 | 0.9995 | 0.9986 | 0.9982 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NT_037436.4:21306199-21315305` | Pc | 9107 | 0.9977 | `FBte0000100` (Dmel\roo) | 9086 | 0.9977 | 0.9993 | 0.9969 | 0.9947 | `FBte0000100` (Dmel\roo) | 0.9993 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:22866035-22867115` | CG33170 | 1081 | 0.9889 | `FBte0000341` (Dmel\Doc) | 1069 | 0.9889 | 0.9935 | 0.9991 | 0.9944 | `FBte0000341` (Dmel\Doc) | 0.9935 | yes | yes | . | `DOC` | 0.9898 | yes | no |
| `NT_033777.3:8101814-8104845` | CG7900 | 3032 | 0.9987 | `FBte0000800` (Dmel\G2) | 3028 | 0.9987 | 0.9997 | 0.9974 | 0.9964 | `FBte0000800` (Dmel\G2) | 0.9997 | yes | yes | . | `G2_DM` | 0.9987 | yes | no |
| `NT_033777.3:10255427-10260813` | Sirt6 | 5387 | 0.9955 | `FBte0000133` (Dmel\I-element) | 5361 | 0.9952 | 0.9955 | 0.9983 | 0.9978 | `FBte0000133` (Dmel\I-element) | 0.9955 | yes | yes | `FBte0000242` (Dtei\I-element):0.96 | `I_DM` | 0.9954 | yes | yes |
| `NT_033777.3:21761178-21768516` | CG42335 | 7339 | 0.9984 | `FBte0000015` (Dmel\mdg1) | 7327 | 0.9984 | 0.9993 | 0.9901 | 0.9713 | `FBte0000015` (Dmel\mdg1) | 0.9993 | yes | yes | . | `MDG1_I` | 0.8787 | no | no |
| `NT_033777.3:23851113-23858726` | CG34355 | 7614 | 0.9873 | `FBte0000918` (Dmel\opus) | 7517 | 0.9873 | 0.9995 | 0.9991 | 0.9876 | `FBte0000918` (Dmel\opus) | 0.9995 | yes | yes | . | `Nomad_I` | 0.8634 | no | no |
| `NT_033777.3:25832743-25841871` | alpha4GT2 | 9129 | 0.9957 | `FBte0000100` (Dmel\roo) | 9090 | 0.9957 | 0.9995 | 0.9980 | 0.9943 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9036 | yes | yes |
| `NT_033777.3:29738315-29739728` | Gnpnat | 1414 | 0.9943 | `FBte0000154` (Dmel\hobo) | 1406 | 0.9943 | 0.9943 | 1.0000 | 0.4752 | `FBte0000154` (Dmel\hobo) | 0.9943 | yes | yes | . | `hobo` | 0.9943 | yes | no |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `k13_w5`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 16 | 16 | 32 |
| `no` | 1 | 0 | 1 |
| total | 17 | 16 | 33 |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `k13_w5`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 21 | 11 | 32 |
| `no` | 0 | 1 | 1 |
| total | 21 | 12 | 33 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `k13_w5`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 16 | 16 | 32 |
| `no` | 1 | 0 | 1 |
| total | 17 | 16 | 33 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `k13_w5`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 21 | 11 | 32 |
| `no` | 0 | 1 | 1 |
| total | 21 | 12 | 33 |

##### Best element of each intron in the FlyBase set, list `k13_w5`

| Best element | Type and subtype (GFF file) | Length of the record | Introns | `covered_90_by_one_target` `yes` | Lowest and highest `best_target_identity_with_gaps` |
|---|---|---:|---:|---:|---|
| `FBte0000100` (Dmel\roo) | LTR Bel-Pao | 9092 | 10 | 10 | 0.8586 to 0.9982 |
| `FBte0000007` (Dmel\412) | LTR Gypsy | 7567 | 8 | 8 | 0.9064 to 0.9962 |
| `FBte0000133` (Dmel\I-element) | LINE I | 5371 | 2 | 2 | 0.9978 to 0.9984 |
| `FBte0000800` (Dmel\G2) | LINE Jockey | 3102 | 2 | 2 | 0.9922 to 0.9964 |
| `FBte0000015` (Dmel\mdg1) | LTR Gypsy | 7480 | 1 | 1 | 0.9713 to 0.9713 |
| `FBte0000154` (Dmel\hobo) | DNA hAT | 2959 | 1 | 1 | 0.4752 to 0.4752 |
| `FBte0000179` (Dmel\Tirant) | LTR Gypsy | 8526 | 1 | 1 | 0.9238 to 0.9238 |
| `FBte0000279` (Dmel\blood) | LTR Gypsy | 7410 | 1 | 1 | 0.9902 to 0.9902 |
| `FBte0000333` (Dmel\springer) | LTR Gypsy | 7546 | 1 | 1 | 0.9929 to 0.9929 |
| `FBte0000341` (Dmel\Doc) | LINE Jockey | 4725 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000559` (Dmel\1360) | DNA P | 3409 | 1 | 0 | 0.9197 to 0.9197 |
| `FBte0000603` (Dmel\Rt1b) | LINE R1 | 5171 | 1 | 1 | 0.9993 to 0.9993 |
| `FBte0000660` (Dmel\flea) | LTR Gypsy | 5034 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000692` (Dmel\rover) | LTR Gypsy | 7318 | 1 | 1 | 0.9807 to 0.9807 |
| `FBte0000918` (Dmel\opus) | LTR Gypsy | 7521 | 1 | 1 | 0.9876 to 0.9876 |

#### The counts of the three lists side by side, both libraries

| List | Column | Introns | `yes` for one record of the FlyBase set | `yes` for one record of the Dfam library | `yes` for either | `yes` for one other intron | `no` for all three |
|---|---|---:|---:|---:|---:|---:|---:|
| `run004` | `covered_90_by_one_target` | 32 | 31 | 16 | 32 | 20 | 0 |
| `run004` | `spanned_90_by_one_target` | 32 | 31 | 16 | 32 | 20 | 0 |
| `k11_w3` | `covered_90_by_one_target` | 32 | 31 | 16 | 32 | 20 | 0 |
| `k11_w3` | `spanned_90_by_one_target` | 32 | 31 | 16 | 32 | 20 | 0 |
| `k13_w5` | `covered_90_by_one_target` | 33 | 32 | 17 | 33 | 21 | 0 |
| `k13_w5` | `spanned_90_by_one_target` | 33 | 32 | 17 | 33 | 21 | 0 |
