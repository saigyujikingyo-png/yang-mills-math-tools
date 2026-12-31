# 第 313 轮　真峰回传后的全零计重和动量范围

2026-12-30。接 [原峰反设 A277.4–9](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)、[#302](math_tools/handoffs/2026-12-15/physical-peakturn302/README.md)、[#308](math_tools/handoffs/2026-12-15/physical-rootmarks308/README.md) 和 [#310](math_tools/handoffs/2026-12-15/physical-longangle310/README.md)。本轮新增的约束是**完整平台之外依然有多项式大小的三维全零原权**。同一截面有单独的低温上端。

## 一　原问题上的位置

用四维各向同性基本表示 \(SU(2)\) Wilson 同一历史、普通 S1 无界支、真实 Gauss 迹、原正转移与有理缝。沿 [Angle 第二节](math_tools/handoffs/2026-12-15/physical-plateau313/Angle.md) 的先后次序，先固定充分大的 \(m\)，取任意晚的指定峰，最后才准增大 \(m\)。指定相、选相传递和原四体积减法全部保留。峰宽 \(T\sim m\log X\)，\(h=h_n=X+O(1)\) 是平台，\(Z(T,1)=2h+O_m(T)\)。改用单位短轴作热时间，增长空间 \((T,1,1)\) 的真整数为 \(P=(k,\ell_1,\ell_2)\)，指数为 \(\mu\)，每根按原重数和 \(e^\mu\) 计权。

1. [E1–8](math_tools/handoffs/2026-12-15/physical-plateau313/Exponential.md) 在 \(S\in[(1-d)T,(1+d)T]\) 给至少 \(h(1-e^{-\sigma T})\) 份 \(P=0,\ |\mu|\le e^{-\sigma T}\)。[四边版 W1–2](math_tools/handoffs/2026-12-15/physical-plateau313/Wide.md) 允许改变旁观边和读取热时。
2. [B1–7](math_tools/handoffs/2026-12-15/physical-plateau313/Bulk.md) 在原峰给 \(p_1(P=0)\ge 1/2+c_mT^{-5/2}\)。用 [R1](math_tools/handoffs/2026-12-15/physical-plateau313/Right.md) 时，扣掉整个浅带后仍有 \(p_1(P=0,-DT\le\mu\le-dT)\ge c_mT^{-5/2}\)。这里 \(d,D\) 是深带常数。[R3](math_tools/handoffs/2026-12-15/physical-plateau313/Right.md) 给两坐标的更高质量。缺 R1 时 B1 只扣去指定质量，深带可独立采用 [S1–4](math_tools/handoffs/2026-12-15/physical-plateau313/Deep.md) 与 [CH11–12](math_tools/handoffs/2026-12-15/physical-rootmarks308/Counts.md)，其中涉及下穿均值的部分另用 [Heat (13)](math_tools/handoffs/2026-12-15/physical-peakturn302/Heat.md)。
3. [N9–10](math_tools/handoffs/2026-12-15/physical-plateau313/Angle.md) 控制原权下动量熵和纵整数截断矩，得到 \(H(P)\le (5/2)\log T+C_m\) 与 \(E\min(k^2,T^4)\le CT^3\)。完整动量熵增长仅为双对数量级。与 #302 的总熵合用后，标签固定时剩余平均条件熵至少 \((7/6)\log X-(5/2)\log T-O_m(1)\)。
4. [低温 C1–3](math_tools/handoffs/2026-12-15/physical-plateau313/Cold.md) 在一般双长截面给 \(K(s)-h e^{-sA(T)}\) 绝对值及非零标记热权至多 \((2+T)^C e^{C T/s}\)，\(1\le s\le T\)。若归首能量 \(w\le W\le T\)，则 \(\log(2+|k|)\le C(\log(2+T)+\sqrt{TW})\)。这同时限制低温逃逸和高纵整数，但仍容许线性能窗出现指数大纵整数。

## 二　需要保留的证明步骤

* [O1–3](math_tools/handoffs/2026-12-15/physical-plateau313/Odd.md) 在同一奇数段热圆上沿步长 \(r\) 的闭路用反对称核消项，控制所有非零动量只需相近三次热迹。[U1–8](math_tools/handoffs/2026-12-15/physical-plateau313/Return.md) 以三只较短盒传回小窗，给归首能量 \(q_0T+o(1)\) 附近的低温含义。
* [N1–4](math_tools/handoffs/2026-12-15/physical-plateau313/Operator.md) 将有限平移群角色行的带重热谱实现为共同的有界解析算子，实轴正半定。算子载体只读谱。[N5–8](math_tools/handoffs/2026-12-15/physical-plateau313/Disk.md) 处理两根斜轴与旁观轴。[Inner](math_tools/handoffs/2026-12-15/physical-plateau313/Inner.md) 给固定内余量的核查和只用长幂的替代。
* E1 以短实段上可删去的少数异常方向构造 Schur 补。E6 的第 \(2k\) 项只付二阶及更高的矩阵系数，允许将有限多项式越过高块奇点。[Cross](math_tools/handoffs/2026-12-15/physical-plateau313/Cross.md) 给三点不够的例子。B3 同时在两点校正图空间，B6 用不等距第三点消去一阶误差。全程没有假设原谱的真本征向量跨盒对齐。

## 三　核验和范围

本地从项目根运行

```sh
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-plateau313/check.py --lean
```

五个独立脚本检验整换基、真缝 Ising、奇环三点边缘、Schur 展开、有限插值及两点回传。[bulk.py](math_tools/handoffs/2026-12-15/physical-plateau313/bulk.py) 采用 3,007 组有理旋转、660 组不等距有限指数和及 3,256 组尺度幂。Lean 4.32 只核 36 条实标量式。无限根、谱插值和 Wilson 上游前提仍属纸面推导。未启新生产链。

紧致 \(U(1)\) 的平坦角和通量不消失。三色 Maxwell 的 \(E=2\pi/x\) 在 \(x=Y\) 时有 \(YE=2\pi\)，固定 \(Y\) 而 \(x\to\infty\) 时 \(YE\to0\)。Banks–Zaks 或热边界 \(\mathcal N=4\) 的同比热表若有界便没有本轮的发散峰，带缝与物质正性也须单核。固定 \(Z_c=1/T_c\) 的解禁闭临界路径不在本轮四轴同比的同史提取上。详见 [Angle 第六节](math_tools/handoffs/2026-12-15/physical-plateau313/Angle.md)。结论尚未排除这些动力学对照、全零堆积，也没有取得有限纵长 32、低温费用闭合或原指定相正隙。

本轮回查 [OpenAI 数学公开树](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15) 和项目登记来源，未加入新的外部数学假设。
