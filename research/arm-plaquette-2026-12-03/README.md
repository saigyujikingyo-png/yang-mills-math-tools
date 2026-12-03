# 电面切口的总减弱量与外臂降噪

[工具卡与复算](math_tools/handoffs/2026-12-03/arm-plaquette/README.md) · [压力核查与加强](math_tools/handoffs/2026-12-03/arm-plaquette/AUDIT.md) · [任意多个微弱改动](math_tools/handoffs/2026-12-03/arm-plaquette/STABILITY.md) · [分离整星的比较](math_tools/handoffs/2026-12-03/arm-plaquette/DEFECT.md) · [真实外臂实验](math_tools/handoffs/2026-12-03/arm-plaquette/MEASURE.md) · [局部噪声下限](math_tools/handoffs/2026-12-03/arm-plaquette/FLOOR.md)

按 8a0a208b 的稀疏稳定性与联合尾，同一空切口可按各电面减弱比例之和控制。总量有界时允许任意相邻及任意多个改动，按各自作用归一后配对差消失。另以树规范下的窄条填充改善按改面数的充分条件。结论沿用固定分离源及原极限顺序。另在两盒旧 64 条 Wilson 链上，逐面四边积分和分层更新将四个原同源行的整链标准误缩小约 36.6–66.7 倍，主行仍未判号。没有证明四维质量间隙。

从离线包根目录运行以下命令。默认在临时目录编译数值交叉检查。Lean 项可去掉。

~~~sh
sha256sum --quiet -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/arm-plaquette
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean
python3 -B "$p/strength.py" --group 1 0 --group 1000000 999999/1000000
~~~
