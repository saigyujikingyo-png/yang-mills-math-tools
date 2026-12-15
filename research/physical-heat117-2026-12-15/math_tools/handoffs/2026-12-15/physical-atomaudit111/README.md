# 第 111 轮　零频窗的独立复核与热秩上端

复核对象是[主稿 N1–N12](../physical-noatom111/README.md)、[时间 N13–N18](../physical-noatom111/TIME.md)、[压强 N19–N22](../physical-noatom111/PRESSURE.md)、[扇形 N23–N27](../physical-noatom111/SECTOR.md)、[两次提取 N28–N38](../physical-noatom111/FUTURE.md)、[折扣 N39–N42](../physical-noatom111/DISCOUNT.md) 和[密度 N43–N50](../physical-noatom111/DENSITY.md)。复核沿用同一张 Wilson 实表、全部标记及重数、共同四体积减法和原相接口。物理形状在原历史中先固定，依序完成加细、扩盒，随后才以 \(u_n=2^nu_0\) 换单位，讨论下文的移动时间。以第 107、108 轮纸面输入为条件。

**新增下端。** [移动立方 A4–A8](MOVING.md) 用三向无限压强 \(p_n^{(s)}=\mathcal P_n(\infty,\infty,\infty,s)\) 取代 N15 中的固定空间首指数。对每个固定 \(s>0\)，有
\[
 H-X_S(T)\gtrsim\min\{H,T^2,(p_n^{(s)})^{-2}\}.
\]
因此 \(\sqrt H p_n^{(s)}=O(1)\) 足以保证直至热秩量级的二次下降。余下情形仍有[时间与密度 A9–A16](TIME.md) 的双侧谱窗、例外层结论和替代 N49 的较短时间判据。[复平面及两次提取 A17](SECTOR.md) 逐步核对 N23–N38，同时把 N39 的三次权重放宽为 \((1+j)^2\log^{2+\eta}(2+j)\)，任意固定 \(\eta>0\)。

## 1　应当先处理 N49

**原版 N49 的联合前提已经足以验收，哪怕只在同一条子列上成立。** N50 作为逻辑蕴含无误，但若把它理解成无严格初值分支中的非空密度改进，就会遗漏这个矛盾。这里说的 N49 是 \(\tfrac12<\alpha<1,\ H\to\infty,\ D=O(H^{-\alpha})\) 及 \(X_S(\sqrt H)/H\to1\) 的合取。后文如改成仅要求正原指数平方和消失，此项警告不适用于改写后的条件。

设 \(X_n J_n=O(1)\) 且无严格初值。沿用 N1 的 \(p_i,H=X_S(1),u_i=Hp_i=1+d_i,\delta=\max d_i,D=\sum p_i|d_i|,\ a=a_n(S)\)。正紧空间盒内 \(H\asymp X_n,\ \delta\asymp a\)，且
\[
 H\delta D\gtrsim1,\qquad H\mathbb E_p d^2\lesssim1 .
\]
所以 \(D=O(H^{-\alpha})\) 强制 \(\delta\sqrt H\gtrsim H^{\alpha-1/2}\)。N18 直接给 \(H-X_S(\sqrt H)\gtrsim H\)，同 N49 第二项矛盾。此证无须任何密度或未来层假设。

还有更强的定量版本。任意 \(0<\theta<1,\ T\ge1\)，
\[
 \boxed{\quad
 \sqrt{X_S(T)}\le
 \frac{\sqrt{H\mathbb E_p d^2}}{\theta\delta}
 +\frac{H}{1+\delta}
 \left(\frac{1+\theta\delta}{1+\delta}\right)^{T-1}.
 \quad} \tag{A1}
\]
确实 \(d_i>\theta\delta\) 的根数至多 \(H\mathbb E_p d^2/(\theta\delta)^2\)，因为每根 \(u_i>1\)。将 \(\sum u_i^T/(\sum u_i^{2T})^{1/2}\) 在这部分用 Cauchy，余部用 \(\sum u_i=H\) 及分母至少 \((1+\delta)^T\)，即得 A1。因而
\[
 D=O(H^{-\alpha})\ \Longrightarrow\
 X_S(T)=O(H^{2-2\alpha})\quad
 (T\ge C H^{1-\alpha}\log H,\ C\text{ 充分大}). \tag{A2}
\]
在 \(T=\sqrt H\) 时右端是 \(o(H)\)。特别地，若有界费用及 \(H\to\infty\)，同一条子列上
\[
   \sqrt H\,D\log H\to0,\qquad
   \liminf X_S(\sqrt H)/H>0 \tag{A3}
\]
已足以给严格初值。因为在反设下 \(\delta\sqrt H/\log H\to\infty\)，A1 取 \(\theta=1/2\) 即冲突。A3 也只需所查空间，不要求 \(b_n\to0\)。

## 2　N1–N12 的量词与首根归一

以下采用[第 107 轮 (3)–(6)](../../2026-12-14/physical-mark107/README.md)、[第 108 轮局部化 §3](../../2026-12-14/physical-windcheck108/PRESSURE.md)、[长轴稿 (2)–(10)](../../2026-12-14/physical-cusp108/README.md) 和[W19–W20](../../2026-12-14/physical-winding108/SIX.md) 作为输入。N3 左端插缝后不增，右端去缝可增加，故误差符号为负。对每个固定整数倍数，终端非零标记能量有正下端，且终端首指数趋零，留时间一求和即给指数尾。若标记下端在紧空间盒内失效，则沿反例列用[相位倍乘](../../2026-12-14/physical-rigid103/POWER.md)造出任意多个不同标记，违反 (3)。本步未上控初端长空间的缝。

N4 的余项核 \(f(v)=\int_0^1(1-u)e^{uv}\,du\) 正且递增，\(f(-v)\le1/v\) 对 \(v>0\) 成立。时间一的一阶导数由凸割线界给出。以 \(B=a_n(S)\to0,\ T=s/B\) 固定 \(s>0\)，除以 \(T^2\)，窗外 \(\lambda<-MB\) 最多付 \(C/(Ms)\)。窗内的正侧最大乘子趋于 \(f(s)\)。终端的 \(Q\) 倍时间缩短把二次项缩为 \(Q^{-2}\)，且任意固定 \(M'\) 的终端窗有正乘子 \(f(-M's/Q)\)。所以 N5 推出 N6。若起点和终端所需固定窗经对角提取，先放开左窗，再令 \(s\downarrow0\)，最后放开右窗，可得
\[
 A_*(S)\ge Q^{-2}A_*(S'),\qquad
 A_*(U)=\lim_{M\to\infty}\lim_n\tfrac12\sum_{|\lambda_i(U)|\le MB}\lambda_i(U)^2 .
\]
若目标是两重下极限，先选 \(M_j\uparrow\infty\) 及层号使第 \(M_j\) 窗趋于该值。任何固定小窗的提取极限都不大于它。只在此后作共同提取。

令 \(D_0=A_G-A_*\ge0\)。对应于 \((2x,qy,qz)\to(2rx,qy,qz)\)，在[有序根 R2](../../2026-12-12/physical-thermal85/ROOTS.md) 取短端 \(x\)，写 \(R=2r-1\)。原指数的绝对值在一端为 \(w>MB\) 时，另一端落在
\[
 ((M/R-K)B,\ Rw+KB],\qquad
 w'\ge(1/R-K/M)w .
\]
固定 \(r,q\) 后 \(K\) 固定。先取 \(n\) 极限，再令外部连续端点 \(\epsilon\downarrow0\)，最后放开 \(M\)，内端可向下取整，得到 \(D_0(2x,qy,qz)\le R^2D_0(2rx,qy,qz)\)。这里必须先把加项吸收到相对误差，直接对全部根平方会多出 \(H B^2\)。把此式和前式相接，除以 \(q^4\)，用 W20，再送 \(r\to\infty\)，余项 \(R^2 C_G(2rx)=O(r^{-4})\)，便是 N7 的 \(y^2z^2 C_G(2x)/4\)。短端换成 1 时需 \(x>1\)，并使用 \(B=b_n\)。移动 \(S_n\to S\) 时，逐轴凸性与 (3) 给局部一致收敛。二阶正热和在小复时间盒受实部处控制，积分两次给正规族，故导数也收敛。乘时间一权重后，取 \(e^\lambda\) 的各阶矩确定二阶测度，支持上端一致。固定窄窗极限因而相同。

N10 的反设会让首根 \(a_n(S_n)\to0\)。先用固定 \(k>0\) 的整数倍率把 N5 送至 \(2^k S_n\)。换到 \(n+k\) 时原指数乘 \(2^k\)，二阶质量乘 \(4^k\)，且以该层自身首指数定义的 \(M\) 倍窗在前一读法只需宽 \(M8^k a_n(S_n)\)。随后对角选 \(k\to\infty\) 足够慢，保留 N5 并使 \(16^{2k}a_n(S_n)\to0\)。这才对新层号 \(m=n+k\) 的每个固定正负移位给出 \(b_{m+d}\to0\)，由局部绕数与 N7 矛盾。[P1](../../2026-12-14/physical-windcheck108/PRESSURE.md) 的下端及固定前移还给 \(Ha^2\gtrsim1\)，保证后尾首根为正。

N11 是 \(\sum p_i d_i=0\) 与 \(H^2\sum p_i^3=Z(1)Z(3)/Z(2)^2\) 的直接结果。小首根时 \(H^{-1}=O(a^2)\)，在 N10 的窗内至多 \(O(H)\) 根，故 \(d_i-\lambda_i=O(\lambda_i^2+H^{-1})\) 的平方和为 \(O(a^2+H^{-1})\)。这给 N1。首根不小时，首根和一根能量夹在两正常数间的奇标记根各有 \(p_i\gtrsim H^{-1}\)，两偏差之差有正下端。若 \(H\) 发散用 \(\delta=e^a-1+O(H^{-1})\)，若 \(H\) 有界用该奇根对 \(K(1)-K(2)\) 的贡献，均知 \(\delta\gtrsim1\)。因此可用固定倍窗覆盖全部 \(d_i\)。再在所选窗用 \(d_i^2\le M\delta |d_i|\)，即 N2。

N12 的符号需要在热概率下先分开，正负一阶绝对和各为 \(D/2\)。舍去 \(|d|<\eta/(H\delta)\) 和 \(|d|>K\delta\)，费用合计至多 \((\eta+C/K)/(H\delta)\)，对两侧都可保留正的固定比例下端。每根贡献至多 \(C K\delta/H\)，得到两侧各 \(\gtrsim\delta^{-2}\) 根。因 \(H^{-1}=o((H\delta)^{-1})\)，用 \(\lambda=\log(1+d)+O(H^{-1})\) 恢复原符号及量级。标记下端排除这些根带有非零平移标记。

## 3　N19–N22 的有序比较与有符号求和

以 N19 的 \(t,t',\tau,r,U_n,\beta_n\) 为记号。R2 的同序比较用于 \(\beta_n-\lambda\)，故 \(D_i=\lambda_i-r\lambda_i'+C_n\ge0\)，
\[
 C_n=(r-1)\big[a_n(\tau,y,z)+(r+1)(t-\tau)U_n\big].
\]
恒等式 \(\lambda^2-r^2{\lambda'}^2=2\lambda(D_i-C_n)-(\lambda-r\lambda')^2\) 给 N20。对固定 \(\epsilon\) 的起点窗，(3) 的时间一导数和二阶热和给 \(\sum\lambda=O_\epsilon(1)\)，再由配分得到根数 \(h_n+O_\epsilon(1)\)。R2 两向比较保证像窗在半径 \(\epsilon/(2r),2r\epsilon\) 的两窗之间，夹层根数 \(O_\epsilon(1)\)，故 \(\sum\lambda'=O_\epsilon(1)\)。于是上端为 \(2h_na_n(t,y,z)C_n+o_\epsilon(1)\)。左边第二份取较大整窗以给下端，在连续端点先送 \(n\to\infty\) 再缩窗。使用零频质量 \(2A_G\) 后恰为 N19。把有符号一阶和换成绝对和会损失此项。

N21、N22 须在 N19 原有的固定层移消失及共同 \(G\) 前提上再加 \(X_n b_n^2=O(1)\)。仅有后者时不能擅自去掉共同聚点前提。由[逐轴 P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 逐次放开 \(y,z\)，除 \(y^2z^2\) 后的两乘积误差为 \(O_{t,\tau,r}(X_n b_n^2(y^{-2}+z^{-2}))\)，在已取层极限后可消去。再用 \(d_n(t)\le(\tau/t)d_n(\tau)\) 和 \(r\downarrow1\)，商的导数项为 \(-2C_G(t)-(t-\tau)C_G'(t)\)。取 \(C_G(t)=t^{-6}\) 的代数对照，\(t=9\tau/5\) 给 \((2/3)(5/9)^5\tau^{-6}\)。

## 4　范围及复算

本次核对的原版 DENSITY.md 的 SHA-256 为
\(\mathtt{cb47fe953eb1094a74291661fc92636a002f1fb61102f470247bf4ad87189f3d}\)。
原版的 N25–N27 及 N36 可按[扇形核查](SECTOR.md) 的取限次序成立。N49 两项同时采用时，见 §1 的更强结论。若要保留例外层结论，可按[较短时间判据 A16](TIME.md) 检查。尚未证明无附加条件时 \(X_n b_n^2\to\infty\)，也未对 \(\sqrt H\,p_n^{(s)}\) 无界的所有层取得 \(R(T)\gtrsim\min(H,T^2)\)。

从项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-atomaudit111/check.py
~~~

脚本只读、离线，使用 Python 标准库。有限有理复算覆盖热概率和时间商、A1 及双向比较的显式常数、移动立方的整换基和曲率差、扇形边界及两端矩、折扣尾部、周期字覆盖和单空间反向对照。最后的反向对照输出 \((k,\lfloor10^6X_S(k^2)/H\rfloor)\)，读数零表示比例小于百万分之一。脚本不核实原格历史、解析延拓、弱极限或无严格初值反设。
