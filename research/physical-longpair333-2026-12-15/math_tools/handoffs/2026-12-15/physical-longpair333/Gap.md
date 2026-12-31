# 由一只固定截面的谱簇读出对数长度上的线性斜率

2026-12-31。条件推导，沿 [#277 A277.1–9](../physical-peakrelay277/README.md)、[#302 末下穿](../physical-peakturn302/Heat.md)、[#329 Pressure](../physical-propagate329/Pressure.md) 与 [#330 Uniform](../physical-rates330/Uniform.md) 的同一条四维各向同性基本表示纯 \(SU(2)\) Wilson 历史。正键概率 Haar，负向取逆，每个正向面只计一次。保留实际时间键、完整 Gauss 迹、通量、三维真平移与整重数、正核、指定支撑相和按实际四体积乘同一密度的共同减法。普通 S1 全尾及 #277 上升输入为前提。部署在 #277 A277.4 堆积反设导出的立方峰上时，先固定充分大的 \(m\) 或任意有限批这样的参数，每批有限相容物理几何、分母、步数、偶步和精度先定，沿原提取在外盒内加细再扩盒，所得实表上才变长度和升层。下文不以每只格上的非整幂实施换轴。

## 一　结论

以当前立方边为单位，固定旁观边 \(1,1\)。写
\[
 b=P_{\rm unit}(\infty,\infty,1,1),\quad d_i(s)=bs-\nu_i(s),\quad
 B(s)=-d_1(s),\quad w_i(s)=d_i(s)+B(s).
\]
普通热指数 \(\nu_i\) 按降序计重。\(h\) 是本层公共平台，
\(H(t,s)=e^{-bts}(Z(t,s)-h)=H(s,t)\)。所有长度共用同一 \(b,h\)。
在任意升层列上假定 \(h\to\infty,\ b\to b_*>0,\ B(1)\to0\)。选固定 \(v>1\)。取固定实形状的共同子列，使每个固定正紧段的正指数有序极限存在。记 \(d\) 为 \(v\) 处趋向首值的份数。于是
\[
 R\longrightarrow\infty,\qquad
 R[B(1)+w_d(v)]\le C_0,\qquad w_{d+1}(v)\ge\gamma>0.             \tag{1}
\]
可直接把 (1) 当作可检验前件。若 \(d=1\)，可用 \(R=1/B(1)\)。两项都为零时 \(R\) 可任意大。多份时 \(R\) 要同时受分裂控制。定义
\[
 \ell=\log R+\tfrac12\log\log R,\qquad
 \alpha=\lim_{s\to\infty}\lim_n\, d_{n,d+1}(s)/s .
\]
这里 \(n\) 先走层极限，各 \(s\) 先固定。则 \(0<\alpha\le b_*\)。对任意 \(0<\eta<\alpha\)，存在只依赖固定数据、子列和 \(\eta\) 的 \(s_0,C\)，充分晚时对同一层**全部** \(s\ge s_0\) 有
\[
 \boxed{\quad
 \min\{(\alpha-\eta)s,\ \ell-C\}
       \ \le\ d_{d+1}(s)\ \le\ (\alpha+\eta)s .
 \quad}                                                        \tag{2}
\]
左端同时下控一切真非零动量根的 \(d_i(s)\) 和 \(w_i(s)\)。上端对 \(w_{d+1}\) 也成立，可在证明中把 \(\eta\) 先减半。这里仅断言普通空间。特别地

* 任意 \(s_n\to\infty,\ \limsup s_n/\ell_n\le1/\alpha\) 有 \(w_{n,d+1}(s_n)/s_n\to\alpha\)。
* \(s\ge(1+\epsilon)\ell/\alpha\) 时已有 \(\ell-O_\epsilon(1)\) 下端。起点是对数长度。与 #329 (1) 相比，还将例外数 \(K\) 换成在 \(v\) 读出的 \(d\)。
* 任取 \(s_n\to\infty\)，若 \(W_n=w_{n,d+1}(s_n)\) 或该空间任一非零动量真能量，且 \(\limsup W_n/s_n<\alpha\)，则 \(W_n\to\infty\)，
\[
              B_n(1)+w_{n,d}(v)\ \ge\ c\sqrt{W_n}\,e^{-W_n}.     \tag{3}
\]
取 (1) 两项和的倒数作 \(R\)，左侧恰零时可取任意更大 \(R\)。由 \(W\ge\ell-C\) 及 \(\sqrt{x}e^{-x}\) 最终递减即得。即使每层只读一次 \(s_n=T_n\)，结论仍适用。#330 Uniform (13) 用的是固定表正支的极限 \(M\)，(3) 用的是实际有限长度。

## 二　斜率的存在和严格正性

由 [#85 P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 有 \(0\le sB(s)\le B(1)\) 于 \(s\ge1\)。由 [#85 R2](../../2026-12-12/physical-thermal85/ROOTS.md)，\(s\ge v\) 时
\[
 \begin{split}
 -B(s)&\le d_i(s)\le C s/R\qquad(i\le d),\\
 d_{d+1}(s)+B(1)&\ge \gamma (v-1)/(s-1),\\
 \frac{d_i(s)+B(1)}{s-1}&\quad\text{非增}.                       \tag{4}
 \end{split}
\]
因 \(h\to\infty\)，任意固定 \(s>0\) 和固定编号的极限指数均非负。确实 A277.2 在该点的二阶热矩有界且普通热迹发散，任一离零定宽窗外的热质量有界。正部分可按 R2、紧性和对角法提取。故
\(g(s)=\lim_n d_{n,d+1}(s)\in(0,b_*s]\) 于 \(s>1\)。在 \(1<s<v\) 用 (4) 的原双向倍率即可，\(d\) 不依赖 \(v\)。\(g(s)/(s-1)\) 非增且有非负极限 \(\alpha\)。一旦证明严格正性，从一个固定大 \(s_1\) 用 (4) 末行即得 (2) 上端，对所有 \(s\ge s_1\) 同时成立。

这里重列 [Stratum483 §二](Stratum.md) 的严格性论证以区别限序。取三只等距的固定热时 \(v_1<v_2<v_3,\ v_1>1\)，步长 \(a_0\)。在空间 \(v_j\) 去掉前 \(d\) 份后，由固定短时初值、割线和二阶热矩，余迹减 \(h\) 至多
\(C(1+t)^2 e^{(bv_j-\epsilon)t}\)，其中 \(\epsilon>0\) 共同，取小于全部 \(g(v_j)/2,b_*v_j/2\)。换轴至空间 \(t\)，也去前 \(d\) 份。先固定 \(t>1\) 过层极限，两向删去的每份均趋于 \(e^{b_*tv_j}\)。在三个 \(v_j\) 做系数 \(1,-2,1\) 的差，故
\[
 \limsup_n\sum_{i>d}e^{v_3\nu_{ni}(t)}
       (1-e^{-a_0\nu_{ni}(t)})^2
       \le C(1+t)^2 e^{(b_*v_3-\epsilon)t}.
\]
若第 \(d+1\) 份极限指数超过 \(b_*t/2\)，单项即给 \(g(t)\ge\epsilon t/v_3-O(\log t)\)，否则 \(g(t)\ge b_*t/2\)。因而 \(\alpha>0\)。此步未把跨层平台并入误差。

## 三　小分裂的 \(d\) 份可以从两向热迹同时扣去

用 #329 的 \(\beta_i\) 和 \(L=\ell-C_*\)。写 \(I_s=\{i:\nu_i(s)\ge bs/2\}\)。任取 \(W=R\) 或 \(W=A R\)，其中 \(A\ge1\) 是稍后选定的常数。#330 Uniform (3) 取 \(w=u=1,\ D\ge A C_0\)，给
\[
 X_i=e^{-W d_i(s)}\quad (i\in I_s),\qquad p_i=e^{-Ws\beta_i}\quad(i\le K),
 \qquad
 \left|\sum X_i^j-\sum p_i^j\right|\le C e^{-L(s-1)}
           \quad(1\le j\le 2K+3,\ 1\le s\le aW).                \tag{5}
\]
\(a>0\) 可先选，与 \(D\) 无关。两表一次和有统一上界，故 Newton 恒等式给相同范围内初等对称和 \(E_j\) 的同阶误差。由 (4)，\(s\ge v\) 时 \(i\le d\) 的 \(X_i\) 全在 \(I_s\)，且 \(X_i\ge e^{-Cs}\)。先取 \(s=v,\ W=R\)，若 \(d>K\) 则 \(E_{K+1}(X)\) 有正下端，矛盾。又 \(E_d(p)\) 有正下端，故
\[
                      d\le K,\qquad R\beta_d\le C .             \tag{6}
\]
这里 \(E_d(p)\le\binom Kd p_d\)。

还可把第 \(d+1\) 份的斜率推到整个窗口。取 \(s=L,\ W=R\)，(4) 给 \(d_{d+1}(s)\ge c/s\)。由 #329 Pressure §三的固定热时 \(v_0\) 估计，
\(\sum_{I_s}e^{-v_0d_i(s)}\le e^{C(1+s)}\)，故
\[
  E_{d+1}(X)\le C\sum_{i>d,\ i\in I_s}X_i
        \le C e^{Cs-cR/s}\le C e^{-L(s-1)}.
\]
由 (5)、(6) 和 \(E_{d+1}(p)\ge e^{-Cs}p_{d+1}\) 得
\[
                       R\beta_{d+1}\ge L-C .                    \tag{7}
\]
缺位时取无穷，(7) 不指固定表的真实无窮端斜率。由 #329 (1)、(2a)，(7) 已证 (2) 下端于 \(s\ge R\)。

为读取较短长度，选 \(A\ge1/a\)，改用 \(W=AR\)。在 \(v\le s\le R\)，由 (7) 有 \(\sum_{i>d}p_i\le C e^{-L(s-1)+Cs}\)。由
\[
  E_{d+1}(X)\ge X_1\cdots X_d\sum_{i>d,\ i\in I_s}X_i
\]
及 (4)、(5)，\(X\) 表尾部一次和也有 \(C e^{-L(s-1)+Cs}\) 上端。于是两表各留前 \(d\) 份后，至少到 \(2d\) 阶的幂和仍以此精度相合。

在这两组头部节点的并集上，合并相同位置仅作插值。以次数 \(\le 2d-1\) 的多项式插值 \(z^{t/W}\)，\(0<t\le R\)。节点在 \([e^{-Cs},C]\)，前 \(2d-1\) 阶导数均不超过 \(C'e^{C's}\)，故 Newton 差商及幂基系数有同样上界。零次和均为 \(d\)。因此
\[
 \boxed{\quad
 \left|\sum_{i\le d} e^{-t d_i(s)}
         -\sum_{i\le d}e^{-st\beta_i}\right|
        \le C e^{-L(s-1)+Cs}\qquad(v\le s\le R,\ 0<t\le R).
 \quad}                                                         \tag{8}
\]
近重根不付逆根距。比较两向时同一组 \(\beta_i\) 在第二和里精确抵消。若逐根先取 \(K\) 次根再比较，(8) 会损失主指数。

## 四　先固定一只热时，再取对数长度的热时

给定 \(0<\rho<b_*/3\)，记 \(I_s^\rho=\{i:\nu_i(s)\ge\rho s\}\)，阈值也可任意减小。对充分大的 \(t,s\) 有
\[
 \left| H(t,s)-\sum_{i\in I_s^\rho}e^{-t d_i(s)}\right|
     \le C(1+t)^2e^{Cs-(b-\rho)ts},\qquad
 \sum_{i\in I_s^\rho} e^{-v_0d_i(s)}\le C e^{Cs}.                 \tag{9}
\]
第二式与第一式的初值由 #329 Pressure §三、#330 Uniform (5) 的证明给出。具体在 \(v_0\) 附近先沿 \(s\) 作时间，由 A277.2 积分两次，扣平台值有 \(e^{Cs}\) 上端。沿短热时作割线和正二差，初值、一阶导与二阶和均有同阶上端。正二差在 \(I_s^\rho\) 上的因子有固定正下端。移除该组以后，剩余二阶和延长至 \(t\) 至多增加 \(e^{(t-v_0)\rho s}\)，再积分两次即得 (9)。未使用 \(h e^{-bts}\) 的一致小量。

设 \(v\le y\le x\le R\)，两者均充分大。按 (9) 展开 \(H(y,x)=H(x,y)\)。若 \(d_{d+1}(x)\le(b-\rho)x\)，左侧的头部 \(d\) 份之外至少还有一份 \(e^{-y d_{d+1}(x)}\)。右侧余项由 (9) 在热时 \(v_0\) 的和控制。用 (8) 去掉两头，得
\[
 e^{-y d_{d+1}(x)}
 \le C e^{Cy-(x-v_0)d_{d+1}(y)}
     +C e^{C(x+y)-(b-\rho)xy}
     +C e^{Cy-L(y-1)} .                                        \tag{10}
\]
这里取 \(L>C\)，把 \(x\) 端的插值误差并入 \(y\) 端。若左侧所用前件不成立，下式由第二项自动给出。因而
\[
 d_{d+1}(x)\ge
 \min\left\{(x-v_0)\frac{d_{d+1}(y)}y-C,\ 
             (b-\rho-C/y)x-C,\ L(1-1/y)-C\right\}.                \tag{11}
\]

先令 \(\rho\) 小，再固定大 \(y\) 使 \(C/y\) 小，取晚层使 \(d_{d+1}(y)/y\ge\alpha-\eta/4\)。因 \(\alpha\le b_*\)，增大 \(s_0\) 后，(11) 给
\[
       d_{d+1}(x)\ge\min\{(\alpha-\eta/2)x,L/2\}
                      \qquad(s_0\le x\le R).
\]
任取 \(0<\theta<1/[4(1+\alpha)]\)。于 \(x\le\theta L\) 已得所需。其余取 \(y=\theta L\) 回代 (11)。第一项至少 \((\alpha-\eta/2)(x-v_0)-C\)，第二项至少 \((\alpha-\eta/2)x-C\)，末项为 \(L-O_\theta(1)\)。稍增常数得到 (2)。

最后检查真平移。在 \([s_0,R]\)，前 \(d\) 份的 \(d_i(s)\le Cs/R\)，与第 \(d+1\) 份之间有共同空隙。由 (6)、#329 (1)、(2a)，在 \(R\) 处这 \(d\) 份均为平凡角色。按 [#308 Transfer (6)](../physical-rootmarks308/Transfer.md) 各有限群行的有序根连续，故它们在该段一直平凡。任何非零真整数均由某个有限群检出。在 \(s\ge R\) 直接用 #329 (1)。这证完 (2)。

## 五　原峰、斜率和不交换的极限

在固定 \(m\) 的原峰，\(T\sim m\log X\)。令 \(r=\liminf\log R/T\)，则 \(\liminf w_{d+1}(T)/T\ge\min\{\alpha,r\}\)。只要 \(R\ge X^{m\alpha-o(1)}\)，极限就是 \(\alpha\)。若 \(R=T\)，得到 \(\log T+\tfrac12\log\log T-O(1)\)，仅需在一只固定 \(v>1\) 额外查首簇宽度。用连续峰时的 \(R\) 跳到原网格时需给 (1) 的两项各加 \(O(1/X)\)，故无更细网格时不宜把 \(R\gg X\) 的输入原样照搬。

若每张固定表都在 [#329 Mass (35)–(36)](../physical-propagate329/Mass.md) 的严格正支，那么对每个固定编号 \(i\)，\(\lim_{s\to\infty}d_{n,i}(s)/s=0\)。这是因为首 \(J_n\) 份指数小，之后每个固定编号在长端趋同一有限 \(M_n\)。所以在这项额外前件下
\[
 \lim_n\lim_{s\to\infty}\frac{d_{n,d+1}(s)}s=0,\qquad
 \lim_{s\to\infty}\lim_n\frac{d_{n,d+1}(s)}s=\alpha>0.             \tag{12}
\]
(2) 在两者之间给出了可检验的长度区段。#329 的 \(\beta_i\) 是窗口内的近似系数，(7) 不容许以 \(s\to\infty\) 的真斜率替换它。
