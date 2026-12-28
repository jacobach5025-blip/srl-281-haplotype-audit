# SRL #281 입력 파일 (검증된 서열 · AF3 JSON)

> 업데이트: 2026-12-28 23:10 KST (v1.2.0)
> 이 폴더의 시퀀스와 AF3 입력 JSON은 모두 공개 데이터(GRCh38 + Ensembl · UniProt · 1000 Genomes)에서 직접 검증해 만든 것입니다.
> **AF3 상태(2026-12-27 09:49 KST 데이터, 2026-12-28 23:10 KST v1.2.0 갱신): 6건 중 5건 실행 완료(25모델), 조건당 seed 1개(n=1) — 5모델은 독립 반복이 아니며 모든 범위는 기술통계다.** (i) `af3_srl932_serca2a_complex.json` (SRL 932 Q86TD4-1, 자연 4-C S294/A296 + SERCA2a, seed 11284, 1,929 잔기) — 5모델 09:03 KST 도착: ipTM 0.18–0.23, cross-chain PAE median 31.5 Å, IDR pLDDT 24.4–26.0, 코어 71.8–76.0, 294/296 접촉 0/5. (ii) `af3_srl857_serca2a_complex.json` (SRL 857 ENSP00000660635, 5-C 참조 N294/S296 + SERCA2a, seed 11285, 1,854 잔기) — 5모델 09:15 KST 도착: ipTM 0.17–0.19, PAE median 31.3–31.5 Å, IDR 21–404 pLDDT 23.5–25.7, 코어 405–857 74.7–76.3, 294/296 접촉 0/5; IDR 최소 0.72 Å은 m3 무질서 꼬리 근접/충돌성 아티팩트. (iii) `af3_srl857_4Chap_monomer.json` (SRL 857 4-C 하플로타입 S294/A296 단량체, seed 11287, 857 잔기) — 5모델 09:24 KST 도착: pTM 0.51–0.52, fraction_disordered 0.51–0.52, has_clash 0, 코어 405–857 평균 Cα pLDDT **86.5–86.8**, IDR 21–404 **22.0–22.4**, 294(S) 17.9–20.7, 296(A) 20.4–22.2. (iv) `af3_srl932_monomer.json` (SRL 932 Q86TD4-1, 자연 4-C S294/A296 단량체, seed 11281, 932 잔기) — 5모델 09:37 KST 도착: pTM 0.48–0.49(m0 0.49, m1–m4 0.48), fraction_disordered **0.55**(5/5), has_clash 0, 코어 480–932 평균 Cα pLDDT **86.0–86.4**, IDR 21–479 **22.9–23.3**, 결실 루프 405–479 **24.5–25.2**, 294(S) 18.5–19.5, 296(A) 19.8–21.6. (v) `af3_srl473_serca2a_complex.json` (SRL 473 canonical 단축형 ENSP00000382518 = Q86TD4-2 = 932의 1–20 + 480–932, IDR 없음 + SERCA2a, seed 11286, 1,470 잔기) — 5모델 09:49 KST 도착: ipTM **0.15–0.17**(m0 0.17, m1 0.16, m2 0.16, m3 0.15, m4 0.15), pTM 0.50–0.52, chain pTM SRL 0.62–0.65 / SERCA2a 0.62–0.66, PAE 최소 27.1–28.9 Å·**중앙값 30.6–31.1 Å**, 코어(21–473) 평균 Cα pLDDT **75.8–76.3**, 신호펩타이드(1–20) 29.0–31.9, SERCA2a 82.6–84.4; 코어–SERCA2a 최소거리 1.90–2.59 Å(m0–m3), **m4는 0.32 Å 중원자 충돌 아티팩트**(SRL 루프 407–SERCA2a 26, 1.0 Å 미만 원자쌍 4개·1.5 Å 미만 9개; `has_clash` 플래그는 5/5 0.0). 세 복합체 모두 **정적 1:1 고신뢰 계면 미예측(uninformative / low-confidence negative)**이며 ‘결합하지 않는다’가 아님 — **산성 IDR(459 aa)을 통째로 없앤 473조차 계면이 예측되지 않았고(ipTM 0.15–0.17)**, 이는 정적 예측 한계(막·ATP/Ca²⁺·보조인자·전장 전하 미반영)이지 IDR 하나의 탓이 아니다. 단량체는 접힘만 시험(결합 시험 아님): 932 코어(86.0–86.4)와 857 4-C 코어(86.5–86.8) pLDDT 범위는 유사했고 405–479 결실은 무질서 영역을 줄였다(fraction_disordered 0.55 → 0.51–0.52). 조건당 seed 1개(n=1)이므로 기술적 관찰이며 구조 불변성을 입증하지 못하고, 복합체 코어 pLDDT 저하(~72–76; 473 75.8–76.3)의 원인도 정할 수 없다. `has_clash` 0.0은 AF3 전역 플래그이고 국소 겹침(473 m4 0.323 Å, 857 m3 0.721 Å)을 배제하지 않는다. 남은 1건(`857` 5-C 단독)은 **여전히 미제출**. 실측 요약은 `results/phase2/af3_srl932_serca2a_audit.json` · `af3_srl857_serca2a_audit.json` · `af3_serca2a_10model_comparison.json` · `af3_srl857_4c_monomer_audit.json` · `af3_srl932_monomer_audit.json` · `af3_srl473_serca2a_audit.json` · `af3_serca2a_15model_comparison.json`, 그림 4–8, `MANUSCRIPT.md` §3.9 참조. AF3 Server 출력 원본(CIF/JSON/MSA, 262 MB + 247 MB + ~35 MB + ~41 MB + ~185 MB)은 재배포하지 않습니다.

## 1. 파일 목록

| 파일 | 내용 |
| --- | --- |
| `SRL_sequences_verified.fasta` | 검증 서열 9종 (932 · 857 자연 5C · 857 가상 4C · 932 키메라 · 473 · 486 · 431 · SERCA2a · SERCA2b) |
| `SRL_sequence_metadata.json` | 길이·SHA-256·좌표·번호 매핑·검증 체크 목록 |
| `af3_srl932_monomer.json` | AF3: SRL 932 aa (UniProt Q86TD4-1, 자연 4C 하플로타입) 단독 |
| `af3_srl857_monomer.json` | AF3: SRL 857 aa (ENSP00000660635, 자연 5C 하플로타입 bypass 산물) 단독 |
| `af3_srl932_serca2a_complex.json` | AF3: SRL 932 (A) + SERCA2a (B), 1,929 잔기 |
| `af3_srl857_serca2a_complex.json` | AF3: SRL 857 (A) + SERCA2a (B), 1,854 잔기 |
| `af3_srl473_serca2a_complex.json` | AF3: SRL 473 canonical (A) + SERCA2a (B), 1,470 잔기 — 대조군 |
| `af3_srl857_4Chap_monomer.json` | AF3: 857 가상 4C 하플로타입 (S294/A296) 단독 — 민감도 |

AF3 JSON은 AlphaFold Server(alphafoldserver.com) 업로드 형식(`dialect: "alphafoldserver"`, `version: 3`, `proteinChain`)이며, #292 때 사용한 `research/erfad-6bt/af3/*_job_request.json`과 같은 스키마입니다. 각 파일은 작업 1건짜리 리스트입니다.

## 2. 핵심 번호 매핑 (932 aa = UniProt Q86TD4-1 기준)

| 구간 | 932-aa 번호 | 설명 |
| --- | --- | --- |
| 신호펩타이드 | 1–20 | `MRALVLLGCLLASLLFSGQA` |
| 장형 삽입부 (long-form insertion) | 21–479 | 459 aa, 산성 저복잡도(IDR) |
| ↳ 857에서 **결실** | **405–479** | **75 aa** `GGDPQEAREPQEAREPQEGAELPEATGTTSHRDRGAQPGPEELNTESMGSETLDMKAEEPEEGHQGRESPIIVAQ` |
| ↳ 857에 잔존 | 21–404 | 384 aa |
| 표준(짧은 형) 잔여부 | 480–932 | 453 aa = canonical 473-aa 서열의 21–473 |
| 리드스루 frameshift 꼬리 (486-aa, 5C 참조 대립유전자) | 471–486 | `EGESHHCCPGRDGGCK` 후 정지 |

- 857-aa 서열 번호: 1–404는 932번과 동일, **405–857은 932번의 480–932에 해당 (k → k+75)**.
- 결실 경계는 genomic **chr16:4,206,953** (upstream 5′ splice site, exon 시작) → 삭제 뉴클레오타이드 226 nt(참조) / 225 nt(4C 대립유전자) = 정확히 75 코돈.
- 롱폼 exon: chr16:4,206,727–4,208,104 (ENSE00002643237, 참조 1,378 nt, 4C 대립유전자 1,377 nt; 1378 mod 3 = 1 → frameshift).
- rs58255304: GRCh38 **chr16:4,206,754 TC>T** (VCF anchor), 5-C 런 16:4,206,755–4,206,759. 전사체(마이너스 가닥) G-런은 ENST00000572111 cDNA의 ~1414–1418.

## 3. ⚠️ 하플로타입 주의 — UniProt Q86TD4-1 vs GRCh38

- GRCh38 참조서열에서 rs58255304 결실만 적용해 번역하면 932 aa가 되지만, 294번 **N**, 296번 **S**가 나옵니다.
- UniProt **Q86TD4-1**은 294번 **S**, 296번 **A**입니다. 차이는 장형 exon 안의 연쇄 미스센스 변이 두 개로 설명됩니다:
  - **rs9924822** (chr16:4,207,285 T/A/C; p.Asn294Ser/Ile) — 1000G phase 3 r²=0.997 (rs58255304와), **C 대립유전자(294S)가 4C 결실 하플로타입에 100%**.
  - **rs9922726** (chr16:4,207,280 A/C; p.Ser296Ala) — 1000G r²=0.858, **C 대립유전자(296A)가 4C 하플로타입에 100%**.
- 따라서 실제 사람의 결실(4C) 하플로타입이 만드는 932-aa 단백질 = **UniProt Q86TD4-1 (S294/A296)**. GRCh38 결실만 적용한 서열은 사람에게 없는 키메라 하플로타입이므로 `SRL_932_GRCh38_del_only_CHIMERIC`로 별도 표기했습니다.
- 857-aa(ENSP00000660635)는 **5C 참조 하플로타입**에서 나오므로 N294/S296을 갖습니다. 4C 하플로타입에서 같은 bypass가 일어나면 S294/A296의 857이 됩니다(가상, `SRL_857_4C_haplotype_HYPOTHETICAL`).
- 또한 추론에 쓰인 "linked marker **rs9924822**"는 중립 마커가 아니라 **코딩 미스센스(p.N294S)**이며 rs58255304와 r²=0.997입니다(5 bp 거리의 rs9922726 p.S296A와도 근접).

## 4. AF3 제출 안내 (제출 5/6 완료 — `af3_srl932_serca2a`, `af3_srl857_serca2a`, `af3_srl857_4Chap_monomer`, `af3_srl932_monomer`, `af3_srl473_serca2a`; 나머지 1건 미제출)

> **실행 기록 1.** 2026-12-27 09:03 KST, `af3_srl932_serca2a_complex.json`(seed 11284, 1,929 잔기, 자연 4-C Q86TD4-1 S294/A296) 5모델 도착 — `research/srl-281/af3_srl932_serca2a/`. 요약: ipTM 0.23/0.20/0.19/0.18/0.18, pTM 0.46–0.47, chain pTM SRL 0.40–0.42 / SERCA2a 0.65–0.69, SRL→SERCA2a PAE min 18.6–29.2 Å·median 31.5 Å(5/5), SRL IDR(21–479) Cα pLDDT 24.4–26.0, 결실 구간(405–479) 23.3–24.0, 코어(480–932) 71.8–76.0, 294번·296번은 SERCA2a와 4.5 Å 이내 접촉 0/5 모델(최소거리 294 19.23–37.50 Å, 296 18.35–34.51 Å; 결실 구간 2.79 Å은 model_2 국소 접촉뿐).
>
> **실행 기록 2.** 2026-12-27 09:15 KST, `af3_srl857_serca2a_complex.json`(seed 11285, 1,854 잔기, 5-C 참조 ENSP00000660635 N294/S296) 5모델 도착 — `research/srl-281/af3_srl857_serca2a/`. 요약: ipTM 0.18/0.19/0.19/0.17/0.17, pTM 0.47–0.48, chain pTM SRL 0.43–0.44 / SERCA2a 0.65–0.69, PAE min 24.2–26.7 Å·median 31.3–31.5 Å, IDR(21–404) Cα pLDDT 23.5–25.7, 코어(405–857) 74.7–76.3, 294/296 pLDDT 23.3–25.4 / 23.2–25.5, 294/296 접촉 0/5 모델(최소거리 294 10.36–60.54 Å, 296 9.42–55.82 Å; IDR 최소 0.72 Å은 model_3의 무질서 꼬리 근접/충돌성 아티팩트, 그 외 1.80–8.97 Å).
>
> **실행 기록 3.** 2026-12-27 09:24 KST, `af3_srl857_4Chap_monomer.json`(seed 11287, 857 잔기, 857 4-C 하플로타입 S294/A296 단량체) 5모델 도착 — `research/srl-281/af3_srl857_4c_monomer/`. 요약: pTM 0.52/0.52/0.52/0.52/0.51, fraction_disordered 0.51–0.52, has_clash 0.0, C-말단 코어(405–857) 평균 Cα pLDDT **86.5–86.8**, IDR(21–404) **22.0–22.4**, 294(S) **17.9–20.7**, 296(A) **20.4–22.2**.
>
> **실행 기록 4.** 2026-12-27 09:37 KST, `af3_srl932_monomer.json`(seed 11281, 932 잔기, 자연 4-C Q86TD4-1 S294/A296 단량체) 5모델 도착 — `research/srl-281/af3_srl932_monomer/`. 요약: pTM 0.49/0.48/0.48/0.48/0.48, fraction_disordered 0.55(5/5), has_clash 0.0, 코어(480–932) 평균 Cα pLDDT **86.0–86.4**, IDR(21–479) **22.9–23.3**, 결실 루프(405–479) **24.5–25.2**, 294(S) **18.5–19.5**, 296(A) **19.8–21.6**.
>
> **실행 기록 5.** 2026-12-27 09:49 KST, `af3_srl473_serca2a_complex.json`(seed 11286, 1,470 잔기, SRL 473 canonical ENSP00000382518 = Q86TD4-2 = 932의 1–20 + 480–932, IDR 없음 + SERCA2a) 5모델 도착 — `research/srl-281/af3_srl473_serca2a/`. 요약: ipTM 0.17/0.16/0.16/0.15/0.15, pTM 0.50–0.52, chain pTM SRL 0.62–0.65 / SERCA2a 0.62–0.66, PAE 최소 27.1–28.9 Å·중앙값 30.6–31.1 Å, 코어(21–473) 평균 Cα pLDDT **75.8–76.3**, 신호펩타이드(1–20) 29.0–31.9, SERCA2a 82.6–84.4, 코어–SERCA2a 최소거리 2.59/2.06/2.29/1.90 Å(m0–m3) 및 **0.32 Å(m4 — SRL 407–SERCA2a 26 충돌 아티팩트; 1.0 Å 미만 원자쌍 4개, has_clash 플래그 0.0)**.
>
> **읽기.** 세 복합체(932 = S294/A296, 857 = N294/S296, 473 = canonical) 모두 **‘정적 AF3가 고신뢰 고정 계면을 예측하지 못했다(uninformative/low-confidence negative)’**이며 ‘결합하지 않는다’가 아니다 — **산성 IDR(459 aa)을 통째로 없앤 473조차 ipTM 0.15–0.17로 고정 계면 미예측(932·857보다 오히려 낮음)**. 정적 단량체 비교에서 932 코어(86.0–86.4)와 857 4-C 코어(86.5–86.8)의 pLDDT 범위는 유사했고 405–479 결실은 무질서 영역을 줄였다(fraction_disordered 0.55 → 0.51–0.52). 조건당 seed 1개(n=1)이므로 기술적 관찰이며 구조 불변성을 입증하지 못하고, 복합체 코어 pLDDT 저하(~72–76)의 원인도 정할 수 없다. AF3 전역 has_clash 플래그 0.0은 국소 겹침(473 m4 0.323 Å, 857 m3 0.721 Å)을 배제하지 않는다.

1. https://alphafoldserver.com 에 로그인.
2. `af3_srl932_serca2a_complex.json` 같은 JSON 파일을 업로드(또는 **Paste JSON**).
3. **미제출 1건:** `af3_srl857_monomer` (5-C 참조).
4. 결과 ZIP을 받으면 `research/srl-281/af3/<job_name>/`에 풀어 달라고 하면 됩니다(각 작업 5개 모델).
5. 총 잔기 수: 단독 932/857, 복합체 최대 1,929 잔기 — AlphaFold Server 한도 이내. 단백질 2개 복합체이며 리간드·이온은 넣지 않았습니다.

## 5. 재현

```bash
cd research/srl-281
python3 scripts/reconstruct_srl.py   # 서열·번호 재구성 (results/transcript_reconstruction.json)
python3 scripts/make_inputs.py       # 이 폴더의 FASTA·AF3 JSON 재생성
```
