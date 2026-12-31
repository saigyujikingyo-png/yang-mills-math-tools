# 第 322 轮　把平台换成同一批真全零根

2026-12-31。采用 [#277](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 普通 S1 无界支及同一历史的全迹、真平移与实表前件，正核换轴保留整数重数和共同体积减法。先固定所需有限菜单和充分大峰参数，再按上游次序加细扩盒，最后取大层。本轮处理扣平台后能否继续使用正性。

1. [Hard H1](math_tools/handoffs/2026-12-15/physical-hardzero322/Hard.md) 及 [Review R1](math_tools/handoffs/2026-12-15/physical-hardzero322/Review.md) 在 \((Y,1,1)\) 的原谱上选同一批三整数全零根，可选重数的一部分。任意有界复热时下，该批热权和平台相差至多 \(C e^{(a-c)Y}\)。R1 允许任意充分大的 \(Y\)，不要求与峰同时长。对平台远大于 \(e^{aY}\) 的一侧，逐根乘绝对误差会付不起。
2. [Patch P1–14](math_tools/handoffs/2026-12-15/physical-hardzero322/Patch.md) 允许实际排序，计数前 \(\lfloor h\rfloor\) 份或不足全取。按此法的少数离窗项另计。余谱含额外的真全零副本，能量 \(w\le W\) 的计数至多 \((2+Y)^C e^{C\sqrt{YW}}\)，按文中范围使用。固定纵整数和固定中心窗上界有 \(Y^{-3/2}\) 因子，[Split](math_tools/handoffs/2026-12-15/physical-hardzero322/Split.md) 在额外首簇斜率及宽度条件下给 \(Y^{-2}\)。
3. [Shortfilter](math_tools/handoffs/2026-12-15/physical-hardzero322/Shortfilter.md) 给短圆的复偏置界。[Audit](math_tools/handoffs/2026-12-15/physical-hardzero322/Audit.md) 同时保留长角与一只横角，距顶窗大于 \(Y^{-1/4}\sqrt{\log(2Y)}\) 且比值趋无穷时，正筛选的高频指数小。[Combine C1–3](math_tools/handoffs/2026-12-15/physical-hardzero322/Combine.md) 将其转成完整一根横整数联合的平移一范数、余类总变差和每行最大质量界。这一步回到 \(Y/T\) 正紧段。余类可以随层改变，不对能量逐根断言。

**前件与反例边界。** 本轮限制了普通 S1 无界支内全零根的去留及远离最高热指数的余谱。没有给出原 Wilson 的新低温动力学小量。紧致 \(U(1)\) 与三色 Maxwell 未因筛选而排除，方盒 \(x=Y\) 的 \(Y(2\pi/x)=2\pi\) 与固定 \(Y\) 后 \(x\to\infty\) 的零极限各自保留。Banks–Zaks 和热边界 \(\mathcal N=4\) 的共形情形未由正性排除。单个 \(Z=Z_c=1/T_c\) 的三维 Ising 临界有限盒没有给上游同史的整组读数。没有给出 32 门槛或全相质量隙。

**复核。** 在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。六个脚本检查有限代数、取整、符号、实例和引用。Lean 4.32 检查 28 个标量步骤及公理表。极限、共同算子和 Wilson 上游均没有整篇形式化。本轮沿用 12 月 31 日 #316 的公开来源查核，未引入新的外部定理或生产链。
