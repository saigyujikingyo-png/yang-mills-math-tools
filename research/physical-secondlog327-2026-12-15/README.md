# 第 327 轮　长边热谱的第二个对数项

2026-12-31。四维各向同性基本表示 \(SU(2)\) Wilson，条件于普通 S1 无界支及全零近零堆积反设。沿 [第 325 轮](math_tools/handoffs/2026-12-15/physical-twoarc325/README.md) 的同一原历史与 [第 326 轮](math_tools/handoffs/2026-12-15/physical-diaglaw326/README.md) 的真实平移。保留正边概率 Haar、反向取逆、正向面只计一次、完整 Gauss 迹、整数重数、指定支撑相、真实时间键、通量、普通整步正核、用到斜切时的同奇偶层两步正核，以及按实际四体积乘同一密度的共同减法。每次先定有限菜单与相容的有理分母、整步和偶步，沿同一提取加细、扩盒，取到同一实表后才升物理层。实补全和可数菜单见各节。取充分大且固定的峰参数 \(m\)。

## 结论

空间长 \(S\) 的列可在另两根单位横轴上带任意缝 \(\psi\)。写 \(\nu_i^\psi(S)\) 为热指数，按降序计重。\(A(u)\) 为普通 \(u,1,1\) 的首指数，\(u\) 在固定正紧段，\(a_u=A(u)/u\ge a_0>0\)。长边 \(S\to\infty\) 无需和下穿峰长 \(T\) 成比例。[Joint (J1)–(J8)](math_tools/handoffs/2026-12-15/physical-secondlog327/Joint.md) 得到固定 \(K\)，对第 \(K+1\) 份起的每一根，以及任意一根非平凡列平移角色，同时有
\[
 u(a_u S-\nu_i^\psi(S))\ge \log S+\tfrac12\log\log S-O(1).
\]
若 \(S B(u)=O(1)\)，其中 \(B(u)=A(u)-bu,\ b=P(\infty,\infty,1,1)\)，可把 \(a_u S\) 换成各自真实首指数。否则保留 (J6) 的损失。删去的固定份可在两缝空间中同时跟踪。原峰附近普通表模数 \(q\asymp S\) 的零余类也取得逐类相对尺度下 \(O(1/\sqrt{\log S})\) 的绝对误差，横行在求和内。这里的尺度是全表质量除以 \(q\)。

**证明顺序**

1. [Audit](math_tools/handoffs/2026-12-15/physical-secondlog327/Audit.md) 独核单位对数项和压强尾；[Contour](math_tools/handoffs/2026-12-15/physical-secondlog327/Contour.md) 给出任意长边的余类矩和竖线法。该稿中的三重对数损失由下一步消去。
2. [Density](math_tools/handoffs/2026-12-15/physical-secondlog327/Density.md) 在阈值上积分计数误差，再对近连续的一段模数比平均。计数必须是整数，逼近后的模数比乘计数却会偏离整数。两者合用排除过大的单份权。第 5 节的高斯表说明，凭这里选用的余类矩，半个双对数系数已不能增加。
3. [Skew](math_tools/handoffs/2026-12-15/physical-secondlog327/Skew.md) 给空间缝的对齐与三只生成元证明。Joint 合并长边和阈值计数两项加强。[Row](math_tools/handoffs/2026-12-15/physical-secondlog327/Row.md) 的单向表在显著强于单根上端的条件下仍保留 \(1/S\) 阶纵零行质量。它没有同史的全套换轴。
4. [Pressure (P1)–(P12)](math_tools/handoffs/2026-12-15/physical-secondlog327/Pressure.md) 把真归首间隔用于缩短压强尾。在 \(b\ge b_0>0,\ \delta=B(u)\downarrow0\) 时，检查 \(S=1/\delta\) 上保持有界的真能量份数 \(J\)，得到
\[
 \liminf \frac{u(b-A'_+(u))}{\delta\log(1/\delta)}
 \ge k_J\ge\frac{1}{4\log(2J)},\qquad k_1=1 .
\]
固定 \(v>u\) 有 \(B(v)\le\delta^{(v/u)^{1/2-o(1)}}\)。相对于 \(\delta\) 的每个固定正幂，若第二份真能量都更大，按 (P11) 可将指数中的 \(1/2\) 提至 \(1\)。跨区间结论与逐点导数的量词分开。

## 边界与复算

削去的是固定份之外及有平移标记的单份大热权，尚未排除全零平台的无限堆积。紧致 \(U(1)\) 或三色 Maxwell 要另核通量、平坦角和正长边首压输入。方盒 \(x=Y\) 给 \(Y(2\pi/x)=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 给零。Banks–Zaks 与热边界 \(\mathcal N=4\) 共形表若在固定形状同比放大时有界，即缺这一无界支。固定 \(Z_c=1/T_c\) 后三向放大的三维 Ising 临界几何另论。未给出原四维低温费用或正质量隙。

本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。四个标准库入口检查有限有理表、生成元、矩、求积、反向对照及部分浮点量。[Audit.lean](math_tools/handoffs/2026-12-15/physical-secondlog327/Audit.lean) 仅核 28 条标量等式和不等式，未形式化谱提取、测度极限或同史上游。无新增生产链。共用 12 月 31 日外部扫描，本轮推导无新增外部定理前提。
