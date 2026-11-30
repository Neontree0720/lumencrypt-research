# Noita Eye Messages — project context for Claude Code

팀: **Lumencrypt (루멘크립트)**: 게임 속 비밀을 찾아 검증하는 연구 팀. 표어 *In crypta lumen* ("숨겨진 곳에 빛을"). 예전 이름은 Team Flashlight였고, 공유 폴더 이름(`Team Flashlight`)은 동기화 경로 때문에 아직 그대로다.

이 저장소는 노이타 눈 메시지(east-1~5, west-1~4) 해독 연구를 이어서 하기 위한 작업 공간이다.
**먼저 `RESEARCH.md`를 읽을 것.** 지금까지의 확정 사실, 기각된 가설, 수치 근거가 모두 정리돼 있다.

## 핵심 데이터
- `data/seq.json`: 메시지별 트라이그램 값(0–82) 수열. 총 1,036개. 대부분의 분석은 이 파일 하나로 시작한다.
- 값 체계: 눈 방향 0=가운데, 1=위, 2=오른쪽, 3=아래, 4=왼쪽. ▽ (왼위, 오위, 아래) / △ (오아래, 왼아래, 위), 값=25a+5b+c.

## 작업 규칙
- 스크립트는 저장소 루트에서 `PYTHONPATH=scripts python3 scripts/<name>.py`로 실행한다. 생성물은 `out/`에 둔다.
- 새 가설은 반드시 **무작위 기준선(셔플 Monte Carlo)과 비교**한다. 반복 3개 수준의 이소모프는 무작위에서도 평균 2.9개 나오므로 근거로 쓰지 않는다.
- 비교할 지문 5종: 연속 중복 0 / 중복 제거 후 빈도 평평(p≈0.5) / 같은 위치의 같은 평문 → 같은 암호문 / 강한 이소모프(반복 5개 이상) 약 13개 / 30칸 창 중 25개 이상 다른 비율 73%. 단, 이소모프 개수는 시뮬레이션의 복사 구조에 좌우되므로 build_real.py의 실제 복사 구조로 비교한다 (§19). 거리 4 반복은 중복 제거 후 비교한다 (§15.1).
- 근거가 부족하면 해독 결과를 지어내지 말고 불확실성을 명시한다.
- 말뭉치(`corpora/`)는 `scripts/fetch_corpora.sh`로 받는다. 게임 텍스트는 저장소에 커밋하지 않는다.
- 결과가 나오면 `RESEARCH.md`의 해당 절과 "기각된 가설 / 남은 가설 / 다음 작업"을 갱신한다.

## 커뮤니티 현황
RESEARCH.md §13 참고. 커뮤니티 합의는 GAK급 덱 암호(S₈₃)이고, 순환군 암호는 체이닝 충돌로 기각됐다. 용어(Funny-looking Obstacle, Stutter Section, Caboose 등)와 증명은 Lymm 위키(https://github.com/Lymm37/eye-messages/wiki)에 정리돼 있다 (§23). 새 가설을 세우기 전에 §13 표를 확인해 이미 기각된 것을 반복하지 말 것.

## 최신 상태 (4차 세션)
RESEARCH.md §14: GAK 덱 모델에서 'B의 0이 길이 4 순환에 있음 + 글자마다 교환 약 40번'이 거리 분포(d4 2배 포함), 근거리 반복, 반복 밀도, 연속 중복 0을 재현한다. 하지만 재동기화와 이소모프 개수는 맞지 않는다. 재동기화와 통계를 동시에 만족하는 섞기 구조를 찾는 것이 다음 과제다 (gak.py, gak_tradeoff.py, gak_top.py).

## 최신 상태 (5차 세션)
RESEARCH.md §15: (1) 커뮤니티의 "거리 4 반복 2배"는 이소모프 사본을 여러 번 센 효과다. 중복을 빼면 p=0.13이라 덱 구조의 근거로 쓰지 않는다 (d4dedup.py, d4family.py). (2) east-1/west-1은 "4칸만 다르고 그 뒤 완전 재동기화"가 두 번 나온다. 덱 모델이라면 글자 섞기들이 길이 5 이하의 관계식(P_X = P_Y)을 만족해야 한다 (e1w1_gak.py). (3) §16: 짧은 관계식 가설은 기각됐다. 어떤 추이적 군(C83~S83)이든 덱 상태가 계속 이어지는 GAK는 이 재동기화를 설명하지 못한다 (gak_rel.py). 공백마다 단어 번호별 고정 덱으로 초기화하는 'wordprog'(gak_word.py)는 재동기화, 반복 밀도, 근거리 반복, 빈도를 함께 맞춘 첫 모델이다. 하지만 연속 중복(1~4개)과 이소모프 개수가 맞지 않는다. (4) §17: 모든 공통 구간을 조사했다 (resync_all.py). east-4/east-5에서도 "짧은 차이 → 완전 재동기화"가 5번 더 나와 덱 상태가 이어지는 GAK는 더 강하게 기각됐다. wordprog는 반증되지 않았지만, 이 시험으로는 글자 단위 기억 없는 모델과 구별할 수 없다. (5) §18: 평문 변형 모의실험(variant_sim.py)으로도 wordprog와 글자 단위 모델은 구별되지 않았다. 우열이 편집 가정에 따라 뒤집히고, 최선끼리는 약 2배 차이다. (6) §19: 실제 복사 구조(build_real.py)를 쓰면 prog·GAK·wordprog 모두 구간 안 반복이 무작위 수준이고 실제 이소모프 분포와 맞는다. 이소모프 개수는 판별력이 없다 (m7만 기각). (7) §20: 연속 중복 0은 prog를 wordprog보다 약 3배 지지할 뿐이다 (dbl0.py; P(0)=0.65 대 0.21). 둘 다 기각되지 않는다. 종합과 다음 과제는 RESEARCH.md §20 '5차 세션 종합'에 있다 (8) §21: 사본 대응표는 두 모델 모두 '상수 대응 하나'를 예측하므로 원리적으로 판별 불가다 (famA_u.py). 새 구조 정보로, 가족 A는 east-1/east-2/west-1에서 각각 두 번 나오고, 첫 출현과 두 번째 출현의 앞 문맥이 다르다. 판별에 남은 길은 크립뿐이다. (9) §22: 변형 문장 쌍 크립(varcrib.py)에서 east-4/east-5의 잦은 재동기화(22글자 안 5번)를 자연 텍스트 변형 쌍으로 만들 수 있는 것은 글자 단위 모델뿐이었다 (wordprog는 0쌍). 처음 나온 판별 증거이며 강도는 약함~중간이다. 정확 일치 크립은 0건이다. Windows 콘솔은 cp949라 ä/ö 출력 시 PYTHONIOENCODING=utf-8이 필요하다. (10) §23 커뮤니티 대조: obstacle/stutter/caboose는 이미 알려져 있었다. 커뮤니티 모델(GAK, 첫 글자도 섞음, 공통 B에서 교환 몇 번)은 우리 'GAK 기각'의 범위 밖이므로, §16–17의 기각을 '서로 무관한 섞기'로 좁혔다. 새 결과로, east-4/east-5 stutter는 같은 평문으로는 불가능하다 (평문 차이 최소 1개, stutter_C.py). 또 섞기 크기에 대한 요구가 지문마다 충돌한다 (gak_single.py). 거리 4 반복 26개는 커뮤니티도 원자료로 센 값이다. 정식 메시지 순서는 E1 W1 E2 W2 E3 W3 E4 W4 E5다.

## 실행 환경 메모 (Windows 작업 PC)
- `python3`는 MS Store 별칭이라 동작하지 않는다. `python`(3.13)을 쓴다. numpy/scipy 설치됨. `corpora/`는 받아 두었다 (fetch_corpora.sh + corp.py).
- `/usr/share/common-licenses/`가 없으면 corp.py는 Python LICENSE.txt 등을 대신 쓰고, sim2.py는 `corpora/en_license.txt`를 읽도록 고쳐 두었다.
- gak.py 계열 스크립트는 다른 스크립트의 앞부분을 `split("if __name__=='__main__':")`으로 잘라 exec한다. 그런 스크립트를 다시 exec할 때는 첫 번째 일치가 exec 줄 자체이므로 `src.index("if __name__=='__main__':\n")`로 자른다.

## 다음 우선순위
`RESEARCH.md` §10, §11 참고. 현재 상태: 구절 상대 진행형 모델에서 '고정 k + 작은 알파벳(A≤35)'은 §12에서 기각됐다. 남은 변형은 '구절마다 다른 k' 또는 'A≥36'인데, 둘 다 검정력이 부족하다. 다음 작업은 이 모델로 크립을 확장하고(글자 번호 체계, 말뭉치), 구절 시작점 정의가 바뀔 때 결과가 어떻게 달라지는지 보는 것이다.
- 3차 세션 스크립트: kfeas.py, kfeas_ctrl.py, kfeas_null2.py (crib_prog.py 확장)
- 2차 세션 스크립트: cyclic.py, affine_group.py, affine_null.py, selfmod.py, prog_sim.py, distgap.py, kscan.py, kdetect.py, kdetect2.py, crib_prog.py
- selfmod.py, prog_sim.py, kdetect.py는 말뭉치(corpora/fi_kalevala.txt 등)와 scripts/sim2.py, srr.py에 의존한다. 실행 전에 fetch_corpora.sh와 corp.py를 먼저 돌리고, 스크립트 안의 말뭉치 경로를 corpora/로 맞출 것.
