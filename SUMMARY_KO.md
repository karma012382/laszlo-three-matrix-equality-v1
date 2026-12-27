# 실수 세 행렬에 대한 László 부등식의 등호 분류

Hu, Lian, Tian은 László 부등식을 모든 차수의 실수 행렬에서 증명하고, 등호가 성립하는 세 행렬이 무엇인지 물었습니다. 답은 이렇습니다. $S>0$이면, 세 행렬이 모두 영이 아니고, 대각합이 0이고, 서로 직교하고, 한 평면에 함께 지지될 때, 그리고 그때만 등호가 성립합니다. 이 분류는 Zixuan He가 2026년 12월 12일 초록에서 먼저 적었습니다. 이 원고는 컴퓨터 증서를 쓰지 않는 증명을 주고, 더 강한 핵노름 부등식의 등호도 분류합니다.

Kangsu Kim | ORCID 0009-0003-3133-8151 | KΛRMA Research | KARMA082@proton.me

2026-12-27 · v1.0.0 · MIT

## 정리 A의 판정법

$[X,Y]=XY-YX$로 두고 세 행렬을 순서대로 돌려 합합니다.

$$
D=A[B,C]+B[C,A]+C[A,B],\qquad
S=\sum_{\rm cyc}\|A\|_F^2\|[B,C]\|_F^2.
$$

항상 $2\|D\|_F^2\le3S$입니다. 하나가 영행렬이거나 세 행렬이 쌍마다 가환이면 정확히 $S=0$이며 양변이 0입니다.

$S>0$일 때는 먼저 $\operatorname{tr} D\ne0$을 확인합니다. $P=2D/\operatorname{tr} D$가 랭크 2인 직교사영이어야 합니다. 각 행렬 $X$에 대해 $PX=XP=X$인지, 대각합이 0인지, 세 행렬이 쌍마다 직교하는지 확인합니다. 조건이 모두 맞으면 $D$의 상이 유일한 지지 평면입니다.

## 정리 B와의 차이

$T(Y)=A\operatorname{tr}([B,C]Y)+B\operatorname{tr}([C,A]Y)+C\operatorname{tr}([A,B]Y)$의 특잇값 합을 $\mu$로 두면 $\sqrt2\|D\|_F\le\mu$입니다. 등호는 다음 세 경우에 정확히 성립합니다.

1. 세 행렬이 선형종속이거나 쌍마다 가환입니다.
2. 세 행렬의 선형생성공간이 한 평면에 지지된 모든 대각합 0 행렬의 공간입니다.
3. 한 평면으로의 직교사영이 생성공간에 속하고 세 행렬 모두 그 사영과 가환합니다. 직교여공간에서는 쌍마다 가환하고, 평면에서는 적어도 한 쌍이 가환하지 않습니다.

첫 두 좌표로의 사영과 두 행렬단위 $E_{12},E_{21}$은 세 번째 경우입니다. $2\|D\|_F^2=\mu^2=4$이지만 $3S=12$입니다.

## 검증 범위

전 차원 결론은 글로 쓴 증명이며 증명 보조기로 형식화하지 않았습니다. 검산기는 그 가운데 유한한 부분을 정수와 정확한 유리수로 확인합니다. 실수 삼중항 4,623개와 다항식 26행이 대상입니다. 정상 실행은 종료값 0, `--force-fail`은 종료값 1입니다. 원고 15절에서 선행 연구와 검산 범위를 설명합니다.

Large language models (Claude Opus, Gemini, and GPT/Codex) were used in proof search, exact-integer verification, and drafting. I directed the research, set the verification standards, reviewed all results, and take full responsibility for the content.
