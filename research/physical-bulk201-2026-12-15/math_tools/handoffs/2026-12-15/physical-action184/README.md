# 第 184 轮狄拉克　用半圈差的同箱率检查总作用读号

2026-12-17。式号 DAC。接 [原式 (29)、(54)–(60)](../physical-stride168/INPUT.md)、[DQ1–9、44](../physical-deficit179/README.md)、[DY1–8、103](../physical-energy180/README.md)、[ND37–49](../physical-density171/REFLECT.md)、[DZ7、10](../physical-thermal181/README.md) 和 [DTX1–10、26–38](../physical-twist183/README.md)。所有新读数都在同一原史的有限格上定义。

## 短报告

**不用壳的判据。** 记总作用 \(x=\beta S/L^2\)，在时间对径两片切开，令 \(\Delta\) 为两半对 \(x\) 的贡献之差。令 \(M=X+O(1)\) 为号数，\(Q=E|e_A-E[e_A\mid x]|^2\)。若在内部不交、总长 \(W\) 的 \(o(M)\) 个区间内，原密度有固定正质量，每段自选方向往前走只许回升一个固定倍数，则
\[
 \boxed{\qquad W\,\Pr(|\Delta|\le1)=O(M)
       \quad\Longrightarrow\quad \liminf Q>0 .\qquad}
\]
可以把密度形状换成在这些区间内到上述形状的一范误差趋零。单峰可只查一段，按峰拆开。\(W/M\) 可以任意大。两半分开取整后读同箱率也够。不需标签、条件补场、均方上端或交换重叠。ND43 的同阶输入给典型双份壳上的线性维数。这里得到**单份原号不能由总作用以趋零错误率读出**。

**定量改进。** 第 11 节进一步只要这些段上有统一密度下端 \(c_0/W\)，总质量至少 \(a>0\)，段数至多 \(aM/8\)。密度可以任意上冲和回落。令 \(\varepsilon\) 为一范拟合误差，也可只取谷底欠量 \(\int (c_0/W-p)_+\)，积分限在所选各段。证明给出
\[
 \boxed{\quad Q+\varepsilon+O(e^{-cV})\ge
        c_* \exp[-C_0 W\Pr(|\Delta|\le1)/M].\quad}
\]
原理是半圈反射把全部分号密度的 Fourier 绝对积分交给同一个半圈差。若几乎处处能读对，许多分号密度在一个区间中几乎只取零或原密度。第 3 节证明每号都要在彼此分离的尺度上反复支付费用，在精确密度条件下至少出现 \(\log(1/Q)\) 的增长。不对号的集合假定区间性。第 10、11 节将必要的对数增长推广到同一格上所有 \(0<h\le c\sqrt{\log(1/Q)}\) 的箱宽和一段收缩的低频窗。

**两种解析延拓。** 第 6 节把真实热容的预算写成有限圆盘内裸配分零点的带符号和。结合实轴压强上端，只需控制靠虚方向的零点，另列原斜率可缩到的盘径。第 12 节令两半取相反的真实裸位移，按实测的半圈差方差扣除二次项，再以四阶余项把所查盘径压到 DAC90 的立方根尺度。DAC91 给出了读号误差消失时这第二只盘必须积累的零点费用。

**同场交叉。** 第 7 节用同两份原场上的一只壳交比和一张三实数表，检验三半或四半条件补场。利用原短时正核，在 \(Q\to0\) 上得到两只交比的乘积下尾尺度 \(\min(M^4,M^2/Q^2)\)。两室的单独无条件检验共存四个实数即可。原来给截面的第二只交比另按 BR 的条件行处理。第 13 节针对 DTX26 的三只原数各做一次直接交换，单项仍允许 DTX39 的正重叠，但同时有两项交比 \(O(1)\) 的概率至多 \(p_\circ+O(Q)\)。更一般的两处门槛见 DAC94，同两根上两壳与原三数、四数的乘积见 DAC98。

未在指定 Wilson 历史上证明上述读数满足充分条件。原号七批在 \(m_A\) 的剩余相关也未上控。没有排尽普通 S1 无界支、零标记堆积、极慢支，未得单尺度 32 或物理质量隙。

## 1　原场、限序及角向接口

保持指定相、原尾、完整 Gauss 迹、首根一份、动量、通量、整数重数及共同四体积减法。先固定有限物理前缀、几何、精度与所需整步，在充分晚的参考外盒取相容充分细格，再扩外盒，最后增物理层。空间 \(u_j(4,8,32)\)，\(u_j=2^j u_0\)，普通 S1 无界支的首根归零热表及实际工作方盒用
\[
 X=K_j(1)^2/K_j(2)\to\infty,\quad
 X[K_j(1)K_j(3)/K_j(2)^2-1]=O(1),\quad M=X+O(1),\quad
 La_{\rm lat}=16u_j,\quad8\mid L,\quad V=L^4,\quad
 L\ge X^4,\quad \beta\to\infty,\quad\beta=O(\log L).
 \tag{DAC1}
\]
工作圆用 DY3 的有界 \(c\)。正边单位四元数概率 Haar，反边取逆，基本表示 \(SU(2)\) 实部取半迹，每张正向面一次。将 \(x\) 中沿时间跨步的面整付该步，空间面各半付前后两步。在时间 \(\pm L/4\) 两张切向原片 \(W_0\) 之间，记含零的半圈份额为 \(B_1\)，其余为 \(B_2\)。两半都按全圆尺度。
\[
 \begin{aligned}
 S&=\sum_p(1-\Re U_p),\qquad d\rho=e^{-\beta S}dU/Z_{\rm W},\\
 x&=\beta S/L^2=B_1+B_2,\qquad\Delta=B_1-B_2,\quad
 q=\Pr(|\Delta|\le1),\qquad x_\#\rho=p(v)\,dv .
 \end{aligned}\tag{DAC2}
\]
由 [B11](../physical-bands140/README.md) 在 \(t=\pm L/8\) 的原片上读对称号 \(A\)。令 \(l\) 为给 \(x\) 的后验众数，同票取小号，空处任取可测版本。用 \(A_1=A\)，\(A_2=Y\) 为另一半反射回第一半后读的号，即 \(t=3L/8,5L/8\) 的远号。穿过 \(W_0\) 反射固定切向边。没有面同时用到两侧未给的边。由逐面分离、逆边 Haar 与反射，
\[
 \begin{gathered}
 (B_1,A_1),(B_2,A_2)\text{ 给 }W_0\text{ 后独立同律},\qquad
 p_j=\Pr(A=j)\in[3/(4M),5/(4M)],\\
 h=e_A,\quad Q=1-E|E[h\mid x]|^2,\quad
 \delta=\Pr(l(x)\ne A_i),\quad \delta\le Q\le2\delta .
 \end{gathered}\tag{DAC3}
\]
时间边条件密度见下节，零六钉为零测，故 \(p\) 存在。最后一项逐后验用平方和夹在最大值平方与最大值之间。

\(K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\) 用单根给外部与六钉内积的原角向投影。原式 (29) 保留同两份、同预定中央整色内**每对同名边逐对**保六钉内积之和，楔列减换序。按 DY7，对任意真实整数 \(n\ge1\)，
\[
 C_h(n)=\langle h,K^n h\rangle-\|E[h\mid x]\|^2,\qquad
                0\le Q-C_h(n)\le C(1-\Gamma_n).
 \tag{DAC4}
\]
\(m_A\) 仍是辅助扩散 \(e^{-v{\cal D}^*_\rho{\cal D}}\) 平稳首末错号率首次达到 \(1/4\) 的整数，\({\cal D}=\beta^{-1/2}\nabla\)。以下任一 \(Q\) 固定正下端加 \(C_h(m_A)=o(1)\)，才由本条接口给固定下降。

## 2　半圈差支付所有分号密度的 Fourier 绝对积分

### 2.1　在每半保留一批均匀分量

在第一半取起点三个空间坐标均偶的时间边，共 \(N=V/16\) 根，互不共面。镜像选另一半。给其余边后，这些根对本半份额的随机贡献是 \(V^{-1/2}\sum_i w_i\)，另有给定常数。各根条件独立，六钉 \(s_i\) 为六条三步路在单位四元数环境空间的向量和。
\[
 w_i=\beta(|s_i|-s_i\cdot U_i),\quad a_i=\beta |s_i|,\qquad
 k_a(w)\ \propto\ e^{-w}\sqrt{w(2a-w)}\,{\bf1}_{0<w<2a}.
 \tag{DAC5}
\]
这是 \(S^3\) 上单轴的截面密度。零钉按常量，给其他边留一条对面边可见其为 Haar 零测。每个 \(a_i\ge3\beta,\ \beta\ge1\) 的根含质量 \(\omega=e^{-2}/2\) 的 \([1,2]\) 均匀分量。分母至多 \(\sqrt{2a_i}\,\Gamma(3/2)\)，区间上分子至少 \(e^{-2}\sqrt{2a_i-2}\)。

记
\[
 m=\lfloor\omega N/4\rfloor,\qquad
 Z_{\rm low}=e^{-48V}\left(\tfrac2\pi\int_0^{1/\sqrt\beta}\sin^2 u\,du\right)^{4V},
 \qquad b=e^{-3\beta N/2}/Z_{\rm low}+e^{-\omega N/16}.
 \tag{DAC6}
\]
本节取 \(m\ge2\)。若好根不足半数，坏星的六面缺损和各至少三，星间不重面，故用 \(Z_{\rm W}\ge Z_{\rm low}\) 得首项。后一下端把所有正边限在距单位元不超过 \(\beta^{-1/2}\) 的球内，以角距三角及 \(1-\cos u\le u^2/2\) 计。好根独立选是否取均匀分量。若好根足半数而选中不足 \(m\)，对选中数取负一次指数矩，上端为 \(\exp(m-\omega(1-e^{-1})N/2)\le e^{-\omega N/16}\)。故每半失败至多 \(b=O(e^{-cV})\)，这是按原片平均的费用。

给 \(W_0\)，保留成功部分，条件半圈次律记为 \(\mu_{W_0}\)。按固定次序留最先选中的 \(m\) 根，其他全部并入随机平移，故对某个次概率 \(\nu_{W_0}\)，
\[
 \mu_{W_0}(dv)=(\nu_{W_0}*K_m)(v)\,dv,\qquad
 K_m=\textstyle{\cal L}(V^{-1/2}\sum_{k=1}^m {\rm Unif}_k[-1/2,1/2]),\quad
 \|K_m\|_\infty\le B=4\sqrt{V/m}.
 \tag{DAC7}
\]
\(K_m\) 也指其密度。Fourier 反演给峰高上端
\(\sqrt V\,\pi^{-1}\int_\mathbb R|\sin u/u|^m du\)。在 \(|u|\le1\) 用 Taylor 的 \(e^{-u^2/8}\) 上端，外用 \(1/|u|\)，积分不超过 \(\sqrt{8\pi/m}+2/(m-1)\)。\(B\) 在充分晚的格统一有界。

令 \(D=K_m*\check K_m\) 为两个独立均匀和之差的密度。它偶且在正半轴非增，因对称区间指标卷积有此性，再分层积分即可。方差 \(m/(6V)\le1/96\)，峰高至多 \(B\)。当 \(|z|\ge1/2\)，向零走半步密度不减。当 \(|z|<1/2\)，半径一的区间含 \([-1/2,1/2]\)，其质量至少 \(23/24\)。所以
\[
 D(z)\le2B\int_{z-1}^{z+1} D(v)\,dv,\qquad
 E\|\mu_{W_0}\|_2^2\le 2Bq .
 \tag{DAC8}
\]
后式用两份平移的差对前式积分，再由 DAC3 恢复原场，丢掉成功限制只能增大右端。这里二范取密度。

### 2.2　用一张条件票保留原先验

给 \(W_0\) 再按 \(A_1\) 的条件律独立取票 \(J\)，\(h_j(W_0)=\Pr(J=j\mid W_0)\)。有 \(\Pr(J\ne A_1)=\Pr(A_1\ne A_2)\le2\delta\)，故 \(\Pr(J\ne l(x))\le3\delta\)。写 \(E_j=l^{-1}(j)\)，定义保留两半都成功的分号次密度
\[
 f_j(v)=E\,[h_j(W_0)(\mu_{W_0}*\mu_{W_0})(v)],\qquad
 0\le\int f_j\le p_j,\qquad
 \sum_j\|f_j-p\,{\bf1}_{E_j}\|_1\le6Q+2b .
 \tag{DAC9}
\]
最后一项先比较未删的两票，每错一次至多两份一范，再用并集。没有将 \(A_1\) 自己当作给片后独立的票。

约定 \(\widehat f(\xi)=\int f(v)e^{-i\xi v}\,dv\)，\(\|f\|_{\cal A}=(2\pi)^{-1}\int|\widehat f|\)。由三角及 Plancherel，
\[
 \boxed{\qquad
 \sum_j\|f_j\|_{\cal A}
 \le \frac1{2\pi}\int E|\widehat\mu_{W_0}(\xi)|^2\,d\xi
 = E\|\mu_{W_0}\|_2^2\le2Bq .\qquad}
 \tag{DAC10}
\]
以下用连续代表，\(\|f_j\|_\infty\le\|f_j\|_{\cal A}\)。如直接掌握未删半圈的 \(E\|\mu^{\rm full}_{W_0}\|_2^2<\infty\)，可按这个数代 \(2Bq\) 并去掉 \(2b\)。不要求给定每一对片都有统一的密度上端。

## 3　局部读数两档分开，每换一次尺度都有费用

此节是实线引理，给出全部证明。对非负可积的 \(e\)，令 \({\cal M}e(y)\) 为以 \(y\) 为中心的各区间上均值的上确界。取 \(S_r f(y)=(2r)^{-1}\int_{y-r}^{y+r} f\)。记
\[
 0<\alpha\le1/2,\quad d=\lceil16/\alpha\rceil,\quad
 \theta=1-2/d,\quad C_*=d^3,\quad e_*=1/(16d^4),\qquad
                  l_0=\alpha/4,\quad l_1=3\alpha/4 .
 \tag{DAC11}
\]
本节 \(d\) 是整数。给 \(f\ge0\) 连续可积、\(\|f\|_{\cal A}<\infty\)，给区间 \(I=[z-r,z+r]\)。若其上存在任意可测集 \(E\) 和 \(\alpha\le g\le1\)，满足
\[
 S_r f(z)\in\{l_0,l_1\},\quad
 e=|f-g{\bf1}_E|\text{ 在 }I\text{ 上},\quad
 |I|^{-1}\int_I e\le \eta ,
 \tag{DAC12}
\]
则
\[
 \boxed{\qquad
  \|f\|_{\cal A}\ge\frac{\alpha}{32d\log C_*}
                      [\log(e_*/\eta)]_+ .\qquad}
 \tag{DAC13}
\]
\(\eta=0\) 按任意正上端趋零理解。\(g\) 允许随位置变化。\(I\) 外除 \(f\) 的全局条件外无要求，尤其不把 \(f\) 硬截断到 \(I\) 再取 Fourier 积分。

### 3.1　一次缩小

取 \(0<\eta\le e_*\)。下证总能找到 \(I'=[z'-r',z'+r']\subset I\)，仍满足 DAC12，误差上端改为 \(C_*\eta\)，同时有某个 \(r'\le t\le r\) 使
\[
                r'\le\theta r,\qquad
             \|S_t f-S_{r'}f\|_\infty\ge\alpha/16 .
 \tag{DAC14}
\]
若 \(\|S_r f-S_{r/d} f\|_\infty\ge\alpha/16\)，把 \(I\) 等切成 \(d\) 段。各段均值的平均就是原均值。把子段中心连续滑动，取一段均值恰为原均值，得 \(r'=r/d,\ t=r\)，误差至多 \(d\eta\)。

否则令 \(J=[z-r/d,z+r/d]\)，其上均值离原均值小于 \(\alpha/16\)，误差均值至多 \(d\eta\le\alpha/32\)。原均值为 \(l_0\) 时 \(J\) 内至少 \(\alpha/8\) 的比例在 \(E\) 中，原均值为 \(l_1\) 时至少 \(\alpha/8\) 的比例在 \(E^c\) 中。前者用 \(|J\cap E|/|J|\ge3\alpha/16-d\eta\)。后者用 \(\alpha|J\cap E|/|J|\le13\alpha/16+d\eta\)。

以 \(e{\bf1}_I\) 的零延拓计算最大均值。有
\[
 |\{ {\cal M}(e{\bf1}_I)> C_* \eta\}|\le
        3 |I|/C_*=(3/d^2)|J|<(\alpha/8)|J| .
 \tag{DAC15}
\]
证明对该开集任一紧子集取有限区间覆盖，每段均值超线。按长度降序贪取不交段，未取段包在某个已取段的三倍放大中，求长度再穷竭即可。取 \(J\) 中前述相反一侧的点 \(y\)，避开此坏集及 Lebesgue 零例外。于是 \(e(y)\le C_*\eta\le1/(16d)<\alpha/8\)。原均值低时 \(f(y)>l_1\)，原均值高时 \(f(y)<l_0\)。

令 \(t=\theta r\)，围绕 \(y\) 的半径 \(t\) 区间全在 \(I\) 内。原均值低时，由 \(f\ge0\)，新均值不超过 \(l_0/\theta\le4\alpha/15\)。原均值高时，删去的部分使用 \(f\le1+e\)，新均值至少
\[
                (l_1-2/d-\eta)/\theta\ \ge\ \alpha/2 .
 \tag{DAC16}
\]
从半径 \(t\) 连续缩到零，必能取到 \(r'\le t\) 使 \(S_{r'}f(y)\) 为相反一档，均值改变量大于 \(\alpha/16\)。DAC15 对这个**事后选出**的半径仍给 \(C_*\eta\) 误差。取 \(z'=y\)，得 DAC14。

### 3.2　同一频率无法反复支付

迭代 \(n\) 次，令 \(r_i\) 为第 \(i\) 次开始的半径，\(t_i\) 为其所取中间半径，\(r_{i+1}\le\min(t_i,\theta r_i)\)。写 \(s(v)=\sin(v)/v,\ s(0)=1\)。任意固定频率有
\[
 \sum_{i=1}^n |s(t_i\xi)-s(r_{i+1}\xi)|\le 2d .
 \tag{DAC17}
\]
证明时令 \(P(v)=v\) 于 \(0\le v\le1\)，\(P(v)=2-1/v\) 于 \(v>1\)。置 \(R=r_i|\xi|,\ b'=r_{i+1}|\xi|\le\theta R\)，上式每一项至多 \(d[P(R)-P(b')]\)。

* \(R\le1\) 时，\(|1-s(v)|\le v^2/6\) 给左边至多 \(R^2/3\)，而右边至少 \(2R\)。
* \(b'>1\) 时，左边至多 \(2/b'\)，右边 \(d(R-b')/(Rb')\) 足够。
* \(b'\le1<R\) 时，\(2-1/R-b'\ge1-b'/R\)，右边至少二。

逐项相消得 DAC17。傅里叶反演逐项取上确界再相加，给
\[
 n\alpha/16\le \sum_i\|S_{t_i} f-S_{r_{i+1}}f\|_\infty
                         \le2d\|f\|_{\cal A}.
 \tag{DAC18}
\]
只要 \(C_*^{n-1}\eta\le e_*\) 就能做 \(n\) 次。因此可取 \(n=\lfloor\log(e_*/\eta)/\log C_*\rfloor+1\)，证得 DAC13。尺度可一次跳过任意大的倍数。没有把一只区间内的高频现象预先指定在某个固定频段。

## 4　把许多原号送进同一估计

### 4.1　可用的区间和密度

取内部不交的有界区间 \(I_i\)，总长 \(W>0\)，在其并 \(D_0\) 上给任意非负拟合密度 \(p_0\)，无需再归一。设有常数 \(a>0,\ 0<\alpha\le1/2\)，以及各自的 \(\lambda_i>0\)，满足
\[
 \begin{gathered}
 \int_{D_0} p_0\ge a,\quad
 \alpha\lambda_i\le p_0\le\lambda_i\ \text{在 }I_i\text{ 上几乎处处},\qquad
 K_0=40/\alpha,\quad \#\{i\}\le aM/(4K_0),\\
 \varepsilon=\int_{D_0}|p-p_0|,\qquad E_0=6Q+2b+\varepsilon .
 \end{gathered}\tag{DAC19}
\]
这里和后面可以取 \(a\le1\)。由 DAC9，对 \(e_j=|f_j-p_0{\bf1}_{E_j}|{\bf1}_{D_0}\) 有 \(\sum_j\|e_j\|_1\le E_0\)。断言
\[
 \boxed{\quad
 E_0\ \ge\ \frac{a e_*}{48}\,
 \exp\!\left[-\frac{2560 d B\log C_*}{\alpha^2 a^2}
                       \frac{W q}{M}\right] .\quad}
 \tag{DAC20}
\]
常数为验证方向保留余量。特别，若 \(\varepsilon=0\)，用 DY103 吸收 \(b\) 也可得到只有 \(Q\) 的下端。下文并不需要这项吸收。

### 4.2　证明

按权 \(\lambda_i |I_i|\) 计，全部区间合计至少 \(a\)。删去此权小于 \(K_0/M\) 的段，再删去 \(\lambda_i<a/(4W)\) 的段，各至多付 \(a/4\)。余下各取中央一半，合计仍有 \(\lambda_i\) 加权长度 \(a/4\) 以上。

令 \(\eta=48 E_0/a\)，只需 \(\eta<e_*\)。零误差可用任意正上端。对每个 \(j\)，从各中央段删去属于 \(E_j\) 且 \({\cal M}(e_j{\bf1}_{I_i})>\lambda_i\eta\) 的点。各段的阈值不同，先按本段限误差再作最大均值。按 DAC15 的同一覆盖证明，删去的总加权长度至多
\[
         \sum_{i,j}3\|e_j{\bf1}_{I_i}\|_1/\eta\le a/16 .
 \tag{DAC21}
\]
剩余点上的 \(p_0\) 质量至少 \(3\alpha a/16\)。若它们见到的号集为 \({\cal J}\)，则该质量至多 \(\sum_{j\in{\cal J}}\int f_j+E_0\)。因 \(E_0<\alpha a/16\)，得
\[
                   \# {\cal J}\ge\alpha a M/10 .
 \tag{DAC22}
\]
每号只选一次，忽略各号的零测点。选中央一点 \(y\in I_i\cap E_j\) 使 \(f_j(y)/\lambda_i\ge\alpha-\eta>l_1\)。半径 \(|I_i|/4\) 的区间仍在 \(I_i\)，其上的 \(f_j/\lambda_i\) 均值至多
\[
           2p_j/(\lambda_i|I_i|)\le 5/(2K_0)=\alpha/16 .
 \tag{DAC23}
\]
往回缩到均值为 \(l_1\) 即满足 DAC12，用 \(g=p_0/\lambda_i\)。DAC13、22 和 \(\lambda_i\ge a/(4W)\) 给
\[
 2Bq\ge\sum_j\|f_j\|_{\cal A}
 \ge\frac{\alpha^2 a^2 M}{1280 d W\log C_*}\log\frac{a e_*}{48E_0}.
 \tag{DAC24}
\]
这就是 DAC20。只要区间族、权和拟合满足 DAC19，可以在同一有限格上对它们做优化。没有在相交区间重复计算同一原号的费用。

### 4.3　单峰、单向有界回升和真实热容

可从更弱的密度条件构造 DAC19。取内部不交的 \(o(M)\) 段，总长 \(W\)，并 \(D_1\)。设 \(\int_{D_1}p_0\ge a>0,\ \int_{D_1}|p-p_0|=\varepsilon=o(1)\)。每段自选方向，沿该方向若 \(v\) 晚于 \(u\) 就有 \(p_0(v)\le B_0 p_0(u)\)，\(B_0\ge1\) 固定。则
\[
 \boxed{\qquad \limsup W q/M<\infty\quad\Longrightarrow\quad\liminf Q>0 .\qquad}
 \tag{DAC25}
\]
否则取 \(Q\to0\)。低于 \(a/(8W)\) 的部分仅有 \(a/8\) 质量。再选充分大的固定 \(H\)。在 \(p_0>H/W\) 处，除去 \(f_{l(v)}<p_0(v)/2\) 的至多 \(2E_0\) 拟合质量，所见各号必有 \(\|f_j\|_{\cal A}>H/(2W)\)。故
\[
 \int_{\{p_0>H/W\}\cap D_1}p_0\le
 3E_0+\frac{5}{4M}\frac{4BWq}{H}.
 \tag{DAC26}
\]
高段可令至多 \(a/4\)。这里 \(E_0\) 使用 \(D_1\) 上的一范误差。

沿各段取当前点及以后 \(p_0\) 的上包络 \(P\)，用满足方向条件的代表即可。它非增，且 \(p_0\le P\le B_0 p_0\)。保留 \(a/(8W)\le P\le B_0 H/W\) 的部分，按 \(P\) 的二倍水平切区间，所留拟合质量至少 \(a/2\)。每个旧段只出固定个新段，各有 \(\alpha=1/(2B_0)\)。新段总长至多 \(W\)，段数最终符合 DAC19。DAC20 与 \(E_0\to0\) 矛盾。

例如原密度单峰时取 \(W=4\sqrt{\operatorname{Var}x}\)，均值两侧各 \(W/2\) 已覆盖 \(3/4\) 以上，再按峰分段。于是
\[
 \sqrt{\operatorname{Var}x}\,q=O(M)\quad\Longrightarrow\quad\liminf Q>0 .
 \tag{DAC27}
\]
若另有 \(q\le C/(1+\sqrt{E\Delta^2})\)，用 DZ10 的 \((8/\pi^2)\sigma^2\le E\Delta^2\le\sigma^2\) 和 DZ7 的 \(0\le\operatorname{Var}x-B_{\rm opp}\le2\sigma^2\)，只需
\[
 B_{\rm opp}=L^2\operatorname{Cov}(Y_0,Y_{L/2})=O(M^2(1+\sigma^2)).
 \tag{DAC28}
\]
\(Y_t\) 为 DAC2 每步份额，\(\sigma^2\) 为其首谐波二阶量。DAC28 使用单峰或上述合适形状。半圈差的反集中另要证明。即使 \(\sigma\) 很大，尖峰和远尾也可同时出现。

### 4.4　逆向的角向读数

DAC20 有无壳的动力学后果。在 DAC19 上，若 \(Q+\varepsilon+2b\to0\)，记
\(t=\log[1/(6Q+\varepsilon+2b)]\)。则 \(Wq\gtrsim M t\)。更直接地，在单峰或 DAC25 的原密度条件下，若沿某列 \(Q\to0\) 而有
\[
                    q\le C/(1+\sqrt{E\Delta^2}),
\]
则 \(W/(M(1+\sigma))\to\infty\)。以单峰的 \(W=4\sqrt{\operatorname{Var}x}\) 为例，得
\[
               B_{\rm opp}/(M^2(1+\sigma^2))\to\infty .
 \tag{DAC29}
\]
这给了指定反集中下常模相对首谐波二阶量的强制增长。由 DAC4，若 \(C_h(m_A)=o(1)\) 且 \(1-\Gamma_{m_A}\to0\)，同样的必要条件全部成立。

## 5　换成同箱计数、有限表或一只真实解析核

按同一箱起点、同一宽度一，令 \(\kappa=\Pr(\lfloor B_1\rfloor=\lfloor B_2\rfloor)\)。给 \(W_0\) 的箱概率向量记为 \(u\)。两箱号差为任一固定整数的概率至多 \(\sum_i u_i^2\)，由 Cauchy。于是
\[
 \kappa\le q\le3\kappa,\qquad
 \sup_{z\in\mathbb R}\Pr(|\Delta-z|\le1)\le5\kappa .
 \tag{DAC30}
\]
末式按 \(|(\lfloor B_1\rfloor-\lfloor B_2\rfloor)-z|\le2\) 计。可始终只在同一原场计这项。等宽箱起点一起平移不变的是上述比较，数值本身允许改变。

用 DY2–3 的未归一真实一步 \(T(s)\)，指数里每一时间步用 \(-(s/\beta)L^2 Y_t\)，全时间边 Haar 积去，不再乘依 \(s\) 的标量。在有限格按同一核作复延拓。两半取共轭参数，反射对称给
\[
 \Phi(t)=E e^{it\Delta}
   =\frac{\|T(\beta(1-it/L^2))^{L/2}\|_{\rm HS}^2}{Z_{\rm W}}\ge0,\qquad
 J=\int_{-1}^1(1-|t|)\Phi(t)\,dt=E\,s(\Delta/2)^2 .
 \tag{DAC31}
\]
\(s\) 为 DAC17 的函数。\(J\asymp q\)，下端在 \(|\Delta|\le1\) 用 \(s(1/2)^2\)，上端按单位段用 DAC30 和 \(s(v)^2\le\min(1,v^{-2})\) 求和。即使不估复核在单点的相位，固定短频区的这个正积分也足够。它和 \(|Ee^{itx}|\) 不同，后者至多 \(\Phi(t)\)。没有将复核称作正传递。

有限表的方向也可明确。对 \(x\) 取任意统一宽 \(h>0\) 的柱密度 \(p_h\)，每箱积分保持原概率。由 DAC7 的单峰均匀和，其分布导数全变差至多 \(2B\)。卷积一份成功半圈与另一半完整条件律，未保部分质量至多 \(b\)。在每只箱内与平均值的一范差至多箱宽乘本箱函数变差，因此
\[
                 \|p-p_h\|_1\le2Bh+2b .
 \tag{DAC32}
\]
可用 \(\int_{D_0}|p_h-p_0|+2Bh+2b\) 上代 DAC19 的 \(\varepsilon\)。正好在一只粗直方图中单峰还不足以得到无误差的单峰前件。

按 [DTX36–38](../physical-twist183/README.md) 的边 Haar 箱取弦径 \(\zeta\) 的代表，以各箱真实 Haar 质量作底。全场权 TV 误差至多 \(d_0=\min(1,e^{48\beta V\zeta}-1)\)，同箱 \(x\) 与 \(\Delta\) 各自偏差至多 \(r_0=24\beta L^2\zeta\)。故
\[
 q\le\widetilde{\Pr}(|\widetilde\Delta|\le1+r_0)+d_0,\qquad
 \|p_h-\widetilde p_h\|_1\le2d_0+2\widetilde{\Pr}
     \{\widetilde x\text{ 距任一箱边不超过 }r_0\}.
 \tag{DAC33}
\]
单面误差至多 \(4\zeta\)，两次权比给 \(d_0\)。固定格时所有相关界点无原子，细化代表箱可收紧误差。要用 DAC20 必向上包围 \(q\) 及误差，不能以粗箱的低峰高直接替换原峰高。

## 6　真实热容、两次实倾斜和裸配分的复零点

以下与区间形状及 \(q\) 独立。固定原格、裸点及归一，记 \(\bar x=Ex,\ {\cal C}=\operatorname{Var}x\)。只用同一个有限维 Haar 积分作解析延拓，设
\[
 \begin{aligned}
 F(z)&=E e^{z(x-\bar x)}
       =e^{-z\bar x}\,Z_{\rm W}(\beta(1-z/L^2))/Z_{\rm W}(\beta),\\
 P(r)&=\log F(r)+\log F(-r)
       =\log E e^{r(x-x')},\qquad (\log F)''(0)={\cal C}.
 \end{aligned}\tag{DAC34}
\]
撇号为独立原样本。原格 \(x\) 有界，\(F\) 整且 \(F(0)=1\)。\(0<r\le L^2/2\) 时有真实二阶差恒等式
\[
 P(r)=\int_{-r}^{r}(r-|t|)\,
       \operatorname{Var}_{\beta(1-t/L^2)}(x)\,dt .
 \tag{DAC35}
\]
被积的 \(x\) 仍以中心的 \(\beta\) 归一。这里变的是计算这项积分的权，没有改原 S1 历史，未用临近裸参数的任何号表。

### 6.1　可任选实步，预算由二次转为一次

按 DY103，只要一段长 \(w\) 的区间有原概率至少 \(1/2\)，便有
\(Q\ge c_1\exp[-C_1(1+w/M)^2]\)。这是同格结论，用原时间边的条件密度下端、好外部不同号的均值相隔及真先验。沿 \(T=\log(1/Q)\) 足够大，取 \(w=2c_2 M\sqrt T\)，\(c_2>0\) 固定充分小，上述区间不可能存在。给 \(x'\) 后用它周围的区间。由对称性及 \((1+\cosh v)/2=\cosh^2(v/2)\) 得
\[
 \begin{aligned}
 {\cal C}&\ge c_3 M^2 T,\qquad
 P(r)\ge 2\log\cosh(c_2 r M\sqrt T/2)\quad(r>0),\\
 Q&\ge c\,\exp\!\left[-C\frac{P(r)+P(r)^2}{r^2 M^2}\right].
 \end{aligned}\tag{DAC36}
\]
首项用 \(E(x-x')^2=2{\cal C}\)。末行在双曲余弦自变量不超过一时用 \(2\log\cosh u\ge u^2/2\)，以上用 \(\log\cosh u\ge u-\log2\)，小 \(T\) 归入前常数。特别地，只要有某个实步 \(r>0\) 满足
\[
                     P(r)=O(\min(r^2 M^2,rM)),
 \tag{DAC37}
\]
就给固定正下端。步长可按有限格选择。若 \(rM\gg1\)，不能用二次预算代替一次预算。不同裸格上的压强不可直接相减来套 DAC35。

### 6.2　只查一只复盘的两块扇区

取任意 \(R>0\)，圆上无根。盘内根按重数记为 \(z_j=\rho_j e^{i\vartheta_j}\)，\(t_j=\log(R/\rho_j)>0\)。用下式的有限和
\[
 {\cal Z}(R)=\sum_{\rho_j<R} 2\sinh(2t_j)(-\cos 2\vartheta_j),\qquad
 {\cal N}(R)=\sum_{\rho_j<R} t_j .
 \tag{DAC38}
\]
裸参数平面里的盘心为 \(\beta\)，半径为 \(\beta R/L^2\)。有
\[
 \boxed{\quad
 |R^2{\cal C}-{\cal Z}(R)|\le4[P(R)-{\cal N}(R)],\qquad
 R^2{\cal C}\le 4P(R)+
 \sum_{\rho_j<R} [\,2\sinh(2t_j)(-\cos 2\vartheta_j)-4t_j\,]_+ .
 \quad}\tag{DAC39}
\]
证明。用 \(B_j(z)=(\rho_j/z_j)R(z_j-z)/(R^2-\bar z_j z)\)。边界模一，\(B_j(0)=\rho_j/R\)。除尽零点后取 \(H=\log(F/\prod_j B_j)\)，圆心取实值，得 \(H(0)={\cal N}(R)\)。在闭盘有邻域可以作此解析选择。边界上
\(\Re H=\log |F|\le\log F(\Re z)\le P(R)\)，后一步因实轴对数凸、两端各由 Jensen 非负。故从 \(P(R)-\Re H\) 的二阶 Fourier 系数直接得
\[
 |R^2 H''(0)|\le4[P(R)-{\cal N}(R)],\quad
 (\log B_j)''(0)=-1/z_j^2+\bar z_j^{\,2}/R^4 .
 \tag{DAC40}
\]
系数的四来自 Taylor 二次项的二和实部的二。共轭成对相加，\(R^2\) 倍实部即 DAC38 每项，得 DAC39。若圆上有根，从内取限，边界根贡献零。全过程只在有限盘内除有限个根。

只有
\[
              -\cos 2\vartheta_j>2t_j/\sinh(2t_j)
 \tag{DAC41}
\]
的根需要在第二个上端支付，必在 \(|\Im z_j|>|\Re z_j|\) 内。靠盘边时每根的正部至多 \(2\sinh(2t_j)-4t_j=O(t_j^3)\)。保留符号可直接用第一式。例如同时验证
\[
       P(R)=O(R^2 M^2),\qquad
 \sum_{\rho_j<R,\ |\Im z_j|>|\Re z_j|}\rho_j^{-2}=O(M^2)
 \tag{DAC42}
\]
即有 \({\cal C}=O(M^2)\)，故 \(Q\) 有固定正下端。可按 DAC39–41 用更小的实际费用替换第二项。该式与 DAC37 不同，允许在 \(RM\gg1\) 处付二次预算，同时要付盘内的根。

**盘径本身的来源。** 按 [U5](../physical-uniform147/README.md) 的原面矩，在 \(s\in[\beta/2,3\beta/2]\) 有 \(E_s x\le C L^2\)，故 \(P(R)\le C R L^2\) 对 \(0<R\le L^2/2\) 成立。取 \(R=L^2/M^2\) 已满足首项。若另接 [DA1](../physical-audit149/README.md) 无源斜率，按 [DMO68](../physical-mode182/README.md) 的积分，
\[
 P(R)\le C(R^2+R L^2\eta_\beta),\qquad
 \eta_\beta=(1+\log\beta)^{C_4}
                     (\beta^{-2}+\beta^{-1}L^{-2}).
 \tag{DAC43}
\]
显式斜率 \(9/(2s)+c_{\rm vac}/s^2\) 的变化率为 \(O(\beta^{-2})\)，余项只乘长度，未微分。于是可改取 \(R=L^2\eta_\beta/M^2\)，裸盘半径仅 \(\beta\eta_\beta/M^2\)。若 \(Q\to0\)，取任一上述盘，DAC36、39 迫使
\[
 \sum_{\rho_j<R}\frac{[\,2\sinh(2t_j)(-\cos 2\vartheta_j)-4t_j\,]_+}{R^2}
                         \ge c M^2\log(1/Q)
 \tag{DAC44}
\]
最终成立。给定 \(T=\log(1/Q)\to\infty\)，在 DAC43 下甚至可以取 \(R=C_5 L^2\eta_\beta/(M^2 T)\)，固定 \(C_5\) 充分大，先把 \(4P(R)/R^2\) 压在 DAC36 首式的一半以内。没有在这些盘里无条件证明零点稀少。只在实轴上逐点知道 DA1 还不够。

## 7　半圈补场和原方框放在同一根上

### 7.1　实际保存的三个数，或两室共用四个数

用 [CR1–7](../physical-cross181/ROOT.md) 的两室。中心 \(x_1=L/4,\ x_2=3L/4\)，在 \(x,t\) 两轴取环距最大值的方框，内外半径 \(\lfloor9L/32\rfloor,\lfloor11L/32\rfloor\)，另两轴全绕。第一室内外壳读全部切向边，交比 \(D_1\) 为两份独立原记录的密度积除以互换外侧后的密度积。附加内侧全部资料、外侧全部资料仍有同一交比，由逐面分隔，内外因子各消一次。

取 \(t=\pm L/8\) 两张近片，在第一室的一半记 \(H_1\)。按第二室分成内、环区、外三份，环区记 \(m_2\)，外份记 \(V_2\)，壳上切向边按 CR 归属。特别 \(m_2,V_2\) 在第一内侧。选择一个实数 \(U\) 从第一内侧和第一半圈的交集中读。基本乘积界允许任意这种 \(U\)。强化界要求只用 \((m_2,V_2)\) 的函数，例如近片上 \(x\in[3L/16,5L/16]\) 的所有完整空间面作用之和。其 \(x\) 坐标距第二室中心至少 \(7L/16\)，在第二外侧，且严格在第一内侧。\(U\) 可以分箱。

每根保留原场的 \(B_1,B_2\)。给它的 \(W_0\) 另按 DAC3 独立补 \(B_3\) 或 \(B_3,B_4\)，各自带反射号 \(A_i\) 只作证明。置
\[
 \begin{aligned}
 x&=B_1+B_2,\qquad
 x^\star=B_1+B_3\quad\text{或}\quad B_3+B_4,\\
 &\text{每根保存 } (U,x,x^\star),\qquad
 \Pr(l(x)\ne l(x^\star))\le \epsilon,\quad
 \epsilon=2\delta\ \text{或}\ 4\delta .
 \end{aligned}\tag{DAC45}
\]
第一种经 \(A_1\) 比较，第二种沿 \(A_1,l(B_1+B_3),A_3\) 比较。每个两两和都给 DAC3 的原错率。两例均有
\(\Pr(Y\ne l(x)\text{ 或 }l(x)\ne l(x^\star))\le\delta+\epsilon\)。
再将两室平移互换，可同时取 \(U_1,U_2\) 和同一对 \(x,x^\star\)。平移后的第一壳实验是第二室的**无条件**实验。下文另外保留 CR 的给截面实验。

按 \(U=u\) 时 \(x^\star\) 的真实边缘，用其分位函数 \(b(u,z)\) 生成 \(x^\star\)，\(z\) 在 \([0,1]\) 均匀。已知 \(U,x^\star\) 的原根以逆分位补 \(z\)，原子内私种子均匀取点。因此 \(z\perp U\)，无需给两份相同的 \(U\)。令 \(s=(U,x)\)，\(G={\cal L}(s,z)\)，对其两份真实独立根交换 \(z,z'\)，记交比
\[
 \Lambda=\frac{dG}{d({\cal L}(s)\otimes dz)},\qquad
 D_*=\frac{\Lambda(s,z)\Lambda(s',z')}
           {\Lambda(s,z')\Lambda(s',z)} .
 \tag{DAC46}
\]
分母零按 \(+\infty\)。\(D_*\) 在此处仅为三个标量的交比。连续例中 \(x\) 及 \(x^\star\) 给第一半原场后各有密度且条件独立，两份均有未给的半圈，由 DAC5 留一根内边即可。因 \(U\) 在第一半内，给它后取混合，联合密度对条件边缘积绝对连续。分箱版按表计算同样成立。右侧交叉号用本行的 \(U\) 解释对方的 \(z'\)，不把对方的 \(x^{\star\prime}\) 原数直接移过来。

### 7.2　两次收缩，一个后验

取
\[
 r_j(u)=\Pr(l(x^\star)=j\mid U=u),\quad R=r_Y(U),\qquad
 \widehat a(s)=l(x),\quad \widehat b(u,z)=l(b(u,z)),\qquad
 G_0=\{\widehat a(s)=\widehat b(u,z)\}.
 \tag{DAC47}
\]
这些号和 \(r_j\) 都无需实际测。固定两概率边缘，核 \(\sqrt{a(s,t)b(s,t)}\) 在每行 \(\int a\,dt\le1\)、每列 \(\int b\,ds\le1\) 时是二范收缩，把双线性配对的两个因子按这两边作 Cauchy 即得。若两只正配核是收缩 \(A,A'\)，另两只是 Hilbert–Schmidt 核 \(B,B'\)，则
\[
       \left|\int A_{11}A'_{22}B_{12}B'_{21}\right|
           \le \|B\|_{\rm HS}\|B'\|_{\rm HS}.
 \tag{DAC48}
\]
分别在两列积分再对所得核用 HS Cauchy，见 [CR27–28](../physical-cross181/POWER.md)。

对第一壳的扩展记录取 \(a=R/p_Y,\ b=\Lambda_1\)，\(\Lambda_1\) 是该表对边缘积密度。这里行在内、列在外，固定内侧后积分远号恰有 \(\sum_j r_j(U)=1\)。对三数表取 \(a={\bf1}_{G_0}/r_{\widehat a}(U),\ b=\Lambda\)，零分母处置零。行积分至多一。令 \({\cal E}\) 表两根均有 \(Y=\widehat a=\widehat b\)，令 \(F_i\) 表第 \(i\) 行与交换后 \(z\) 读出的号和原行 \(\widehat a\) 不同。于是对任意 \(J\subset\{1,2\}\)，
\[
 \begin{aligned}
 E\sqrt{RR'/(p_Yp_{Y'}D_1)}&\le1,\\
 E\frac{{\bf1}_{\cal E}\prod_{i\in J}{\bf1}_{F_i}}
                {\sqrt{RR'D_*}}&\le\epsilon^{|J|/2},\\
 E\,{\bf1}_{\cal E}\prod_{i\in J}{\bf1}_{F_i}
                      (D_1D_*)^{-1/4}
              &\le\sqrt{p_{\max}}\,\epsilon^{|J|/4}.
 \end{aligned}\tag{DAC49}
\]
首两式分别用 DAC48，交叉核取各表密度平方根，要求 \(F_i\) 时再乘该表错误指示，其 HS 范数至多 \(\sqrt\epsilon\)。在三数表上先去掉 \(Y=\widehat a\) 的限制，仅在保留时以 \(r_{\widehat a}(U)\) 代 \(R\)。起点为真根，正配密度为零处的扩展四核积分只会放宽上端。末式在**同两根**上 Cauchy，\(p_{\max}=\max_jp_j\)。没有把乘积当成新的似然比。

取 \(J=\varnothing\) 即有
\[
 \boxed{\quad
  \Pr(D_1D_*\le k)\le 2(\delta+\epsilon)+\sqrt{p_{\max}}\, k^{1/4}.
 \quad}\tag{DAC50}
\]
临界处还有不需短时正核的检验。对任意 \(t>0\)，两份 \(R,R'\) 都大于 \(t\) 时用首式，剩余情形指定小的一行，该行在真双根上的交叉读对概率至多 \(t\)，因另一根的 \(z\) 独立均匀。再用单错的末式，得
\[
 \Pr\{D_1\le a,\ D_1D_*\le k\}
 \le 2(\delta+\epsilon)+\frac{p_{\max}\sqrt a}{t}
                  +2t+2\sqrt{p_{\max}}(k\epsilon)^{1/4}.
 \tag{DAC51}
\]
因此 \(a=o(M^2), k=O(M^2)\) 时，左端正下界给 \(\liminf Q>0\)，即使单独看两个交比都不知道固定门槛处的重叠。可以把左边的两个条件换成各自 \(D_1\le a,D_*\le b\)，取 \(k=ab\)。

### 7.3　只在原近片一侧读 \(U\) 时的乘积下尾

下文用 SP26 的真短时前件及其第一式。令
\[
 R_0=\Pr(Y\mid m_2,V_2)\text{ 在实际号取值},\qquad
 B_0=[1+\log R_0/\log M]_+ .
 \tag{DAC52}
\]
此处 \(B_0\) 为原后验指数，与半圈数无关。由于 \(U\) 是 \((m_2,V_2)\) 的函数，给后两项逐号求和得
\[
                   E(R/R_0)\le1 .
 \tag{DAC53}
\]
分母原律几乎处处正。此处并未假设三数表的后验就是原壳的后验。

沿 \(Q\to0\)，在真实两根上有
\[
 \boxed{\qquad
       \frac{\min(M^4,M^2/Q^2)}{D_1D_*}=O_{\Pr}(1).
 \qquad}\tag{DAC54}
\]
这里 \(O_{\Pr}(1)\) 指紧。逐一证明。先固定 \(0<\tau<1\)，只在 \({\cal E}\) 内计，另失至多 \(2(\delta+\epsilon)\)。由 DAC53，任意 \(K>1\)，两根均 \(R\le K R_0\) 的失败至多 \(2/K\)。任一行 \(R_0\le\tau\) 时要求该行交叉猜错，另失至多 \(2K\tau\)。

* 两行都低时，DAC49 的双错式直接给 \(M^2/(Q^2 D_1D_*)\) 紧到上述例外。
* 至少一行 \(R_0>\tau\) 时，第一项 \(B_0>1/2\) 或第二项 \(B'_0>1/2\) 最终成立。按 [SP26](../physical-split182/STEPS.md)、[BR7](../physical-braid183/BRAID.md)，在该事件上 \(M^{2+B_0+B'_0}/D_1\) 紧。用 \(M^{B_0}\ge M R_0\)，得 \(M^4R_0R'_0/D_1\) 紧。若两行都高，再乘 \(1/D_*\) 即可，其原均值至多一。
* 若只第一行高，对第二行要求交叉猜错。DAC49 的第二式取 \(J=\{2\}\)，说明 \(1/(Q RR'D_*)\) 紧到所列例外。由 \(RR'\le K^2R_0 R'_0\)，乘上前一项得 \(M^4/(Q D_1D_*)\) 紧到所列例外。调换两行同样。

先取 \(K\) 大，再取 \(\tau\) 小，最后对固定两者应用紧性，即得 DAC54。正格上的 \(Q>0\) 见 DY103。末项允许 \(\delta\) 远小于 \(1/M\)，交叉错误只付 \(\delta\)，未将其先替换成原片平移错率。

用 [BR27](../physical-braid183/PRODUCT.md) 同两根、各自截面 \(m_2\) 的送达行核，令 \(D_2^\times\) 为原第二室的 BR3 交比。取各自真核给根补行数，边缘不变，有限个事件可求并，故
\[
 \frac{\min(M^4,M^2/Q^2)}
      {D_1\,\min(D_*,D_2^\times)}=O_{\Pr}(1),\qquad
 E\min\!\left(1,\frac{C M^2}{D_1\min(D_*,D_2^\times)}\right)\to0
 \quad(C<\infty).
 \tag{DAC55}
\]
最后一式还可用平移互换室后、四数同时保存的两对 \(D_{1,i}D_{*,i}\) 之小者作分母。任一检验有正的下极限就给 \(\liminf Q>0\)。\(D_2^\times\) 使用各自原条件行的再解释，不能把它默换成给同一截面取两根的旧交比。DAC55 是共同下尾，不提供任何一项的所需反向上端。若将 \(U\) 取常数，\(D_*\) 在四半时就是 DTX31 的两个总和表。那一特例可直接用该式，毋须 \(D_1\)。

### 7.4　只保存离散报告

\(U\) 本来就允许取整。对 \(x,x^\star\) 用同一宽 \(h\) 的箱中点直接取整，号图改为以中点为中心、半径 \(h\) 上按长度取 \(l\) 的众数。若错，则这段至少一半的长度都错，且在真值半径 \(2h\) 内。由 DAC7 对第一半成功分量的平移 TV 上端 \(B|v|\)，其余付 \(b\)。第一半时间边从不读近远号，混合后该上端仍适用于任一份带其任一半原号的总值。因此每份两两和的错率可上代为
\[
                   \delta_h=\min(1,4(\delta+b+2Bh)).
 \tag{DAC56}
\]
中间桥 \(B_1+B_3\) 在证明中同样取整。DAC49–51 用 \(\delta_h\) 代 \(\delta\)，\(\epsilon\) 随之替换。DAC54–55 用 \(Q+b+h\) 代 \(Q\)，沿 \(Q+h\to0\) 有效。分位变换在取整后重作。保存箱表的边缘、条件行及交叉行即可，无须在零概率箱指定虚假的真权。

## 8　三个反向核查

### 8.1　对数费用不能从半圈条件结构中删去

下面的连续标量模型保留 DAC3 的条件独立和对称。令整数 \(n\ge1,\ D=2^{n+1}\)，每个号的一格宽 \(D\)。先在 \([0,1]\) 取帐篷 \(H_{c,r}(v)=(1-|v-c|/r)_+\)，定义
\[
 g_n(v)=H_{1/2,1/2}(v)+\tfrac12
 \sum_{k=2}^{n+1}\{H_{2^{-k},2^{-k}}(v)+H_{1-2^{-k},2^{-k}}(v)\}
        =\min(1,Dv,D(1-v))\quad(0\le v\le1).
 \tag{DAC57}
\]
区间外为零。每加一级把左右两端尚未填满的斜坡宽度减半，逐段线性即证。伸长 \(D\) 倍后质量 \(D-1\)。取号 \(j\) 在 \(0,\ldots,M-1\) 均匀，第 \(j\) 格左端 \(j(D-1)\)。在伸长平移后的每个帐篷上，以其高度 \(a\) 乘实半径 \(r\) 再除 \(D-1\) 作为选择概率。令隐藏资料为号和帐篷。给隐藏资料后每份 \(B_i\) 独立均匀于长度 \(r\)、中心为该帐篷真实中心一半的区间，\(A_i=j\)。半圈和恰有该归一帐篷密度。每份至少有一单位均匀噪声。

原总密度为梯形，即 \([0,M(D-1)]\) 与 \([0,1]\) 两只均匀律的卷积，单峰且中部常数。只有邻格的一单位重叠有两项后验 \(v,1-v\)，故
\[
 \begin{aligned}
 Q&=\frac{M-1}{3M(D-1)},\qquad
 \delta=\frac{M-1}{4M(D-1)},\qquad
 \operatorname{Var}x=\frac{M^2(D-1)^2+1}{12},\\
 q&=\frac1{D-1}\sum_{\text{帐篷}}a(2-1/r)
     =\frac{2n+2/D}{D-1},\qquad
 E\Delta^2=\frac{\sum a r^3}{6(D-1)}\asymp D^2 .
 \end{aligned}\tag{DAC58}
\]
这里每份给定帐篷的差为中心三角密度，\(\Pr(|\Delta|\le1\mid r)=2/r-1/r^2\)。\(\sum a=n+1\)，\(\sum a/r=2-2/D\)。因此取中部 \(W\asymp MD\)，恰有
\[
          Wq/M\asymp \log(1/Q),\qquad
       \operatorname{Var}x/(M^2 E\Delta^2)\asymp1 .
 \tag{DAC59}
\]
说明 DAC20 的对数量级在这种条件结构中不能提高。DAC28 所用的半圈差反集中也不能只靠二阶量推出。将每半另加独立固定方差中心高斯仍有这些量级。总密度仍单峰，因中心化对称单峰卷积保留此性。粗化总值后 \(Q\) 由条件期望收缩不减，反向按各格中界分号，每给噪声 \(z\) 只在宽 \(O(1+|z|)\) 的端部有错误，故均值 \(O(1/D)\)。给 \(r\) 的差密度上端 \(1/r\)，下端取原差和噪声差均在半步内，得同阶 \(1/r\)。这也检验了仅有固定高斯余量的局限。

无额外高斯时，令 \(H=M(D-1)\)，DAC34 正好给
\[
 F(z)=\frac{\sinh(Hz/2)}{Hz/2}\,\frac{\sinh(z/2)}{z/2}.
 \tag{DAC60}
\]
零点在 \(2\pi i k/H,2\pi i k\)，\(k\ne0\) 逐族计重数，首对已给 \(H^2\) 阶负二次幂和。对大 \(rH\)，\(P(r)\) 有 \(rH\) 阶，允许取 \(r\) 很大使 \(P(r)/(rM)^2\) 很小，仍有 \(Q\to0\)。这检验 DAC37 和 DAC42 的区别。

### 8.2　没有密度条件时一次差读数会失效

给号 \(j\) 后，每半独立均匀于长度一、中心 \(2j\) 的区间，\(j=1,\ldots,M\)。总作用完全读回号，\(q=1,\ W=4M\) 的一段可以覆盖全部质量。分号密度为相互分开的帐篷，\(Wq/M\) 有界。若只用覆盖长度，DAC25 的结论便是错的。使每半另有趋零的平滑独立扰动可把 \(Q=0\) 换成 \(Q\to0\)。

### 8.3　交叉的尺度

在三数表中若 \(U\) 与取号完全独立，而且 \(x,x^\star\) 给号后是独立报告，设每份以概率 \(e\) 改为均匀独立的号，正确保留的概率为 \(1-e\)。其余细节用独立的连续箱内噪声。则只看两报告的表为
\[
       G_{ij}=(1-e)^2{\bf1}_{i=j}/M+(2e-e^2)/M^2 .
 \tag{DAC61}
\]
两份各自正确、号互异时 \(D_*=[1+M(1-e)^2/(2e-e^2)]^2\)。若第一壳为独立表，这正是 \(M^2/e^2\) 阶。这里检验 DAC49 的有限表步骤。此例没有构造满足 SP26 的物理传递，也没有产生实际壳的 Haar 环区。DAC57–61 的对照都未更换或否证目标历史。特别是 DAC57 的 \(Q\) 由真实相邻重叠算得，与只看一个事先选坏的解码器不同。

## 9　规群、限序及紫外反查

同 [DZ73–74](../physical-thermal181/README.md)、[DMO56](../physical-mode182/README.md) 和 [DTX74](../physical-twist183/README.md) 保持以下区别。

* 紧致 \(U(1)\) 沿一轴所有边同加角 \(\vartheta\)，面、\(x\)、\(\Delta\)、DAC31、34 全部不变，绕轴相位却多 \(e^{iL\vartheta}\)。这些作用读数不能还原平坦角。自由 Maxwell 去纵向及谐和后，一色和三色的欧氏实平方数为 \(3n_c(V-1)\)，\(n_c=1,3\)，所以 \({\cal C}=3n_c(V-1)/(2V)\)。小比热本身与无质量色散相容。紧圆磁模亲和 \([4v_1v_3/(v_1+v_3)^2]^{n_c}<1,\ v_i=\coth(\pi i/32)\)。保留整数电磁通量时三色的 \(\varrho^{-3}\) 三迹比 \(64/27\)，没有代入 DAC1。
* 沿空间纵长 \(x_b\) 的首模，横宽 \(Y_b,Z_b\)，有
\[
 a_{\rm lat}E=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x_b),\qquad
 x_b E\to2\pi,\qquad
 \lambda_{\rm aux}^{(2)}=8\sin^2(\pi a_{\rm lat}/x_b).
 \tag{DAC62}
\]
  先在每只定形盒加细。固定 \(Y_b,Z_b\) 再增长 \(x_b\)，\(Y_b E\to0\)。若 \(x_b=Y_b\to\infty\)，固定 \(Z_b\)，则 \(Y_b E\to2\pi\)。仅拉长传递轴且固定空间 \(x_b\) 时，能量仍为 \(2\pi/x_b\)，须另放大空间。三色只改重数。
* 固定形状共形表 \(1+3e^{-t/2}\) 的三迹行列式为 \(3e^{-1/2}(1-e^{-1/2})^2>0\)，热秩有界而物理能量可以按盒长倒数消失。形式两圈项 \(2-40z\) 在 \(z=1/20\) 归零不判定 Banks–Zaks 相。超对称热对照要随换轴搬热反周期自旋，超迹不能充作正概率。积去物质不保证 DAC3、5。三维 Ising 解禁闭比较固定临界热宽 \(Z_c=1/T_c\)，只增其余三向，\(Z_c/u_j\to0\)。固定裸 \(N_\tau\) 先加细则 \(N_\tau a_{\rm lat}\to0\)。都没有沿四向同比的限序。
* 当 \(\beta\asymp\log L\) 时 \(4\sin^2(\pi/L)\ll1/\beta\)。将裸 \(1/\beta\) 乘 \(a_{\rm lat}^{-2}\) 不能得到物理质量。归一正弦余弦对的逐点平方和 \(2/V\) 对首模和 \(k=\pi/2\) 紫外模都成立，后者辅助二次根为四。原式 (58) 中 \(d\chi\)、有序色括号及混合项未省略或逐项定号。DAC45 的独立补场只作积分，未加入实际七批步骤，也没有替换原式 (29) 的中央投影。

## 10　同一格的一整段分辨率和小频率

这一节给 DAC25 的定量版本。无需把单位箱选作唯一的格。仍在原角向前件之外，不用任何壳交比。令 \(\Phi\) 如 DAC31，定义
\[
 R(h)=\frac W{M h}E(1-|\Delta|/h)_+,\qquad
             T=\log(1/Q),\qquad h>0 .
 \tag{DAC63}
\]
这个期望等于给两半共用一只均匀随机箱起点后同箱的概率，箱宽为 \(h\)。给两数后，间距小于 \(h\) 时恰有间距除以 \(h\) 的概率在中间出现箱界。与两半各自独立取箱起点不同。

设 DAC25 的原拟合条件，段数 \(k=o(M)\)，沿 \(Q\to0\) 取列，允许 \(\varepsilon\to0\) 任意慢。存在只依赖固定参数的正数 \(c_6,c_7,c_8\)，使在充分晚的同一格上
\[
 \begin{aligned}
 T_0&=\min\big\{T,\log(1/\varepsilon),\exp(c_6 M/k)\big\},\\
 \boxed{\qquad
 \inf_{0<h\le c_7\sqrt T} R(h)\ \ge c_8 T_0,\qquad
 \int_{-1/(c_7\sqrt T)}^{1/(c_7\sqrt T)}\Phi(t)\,dt
                      \ \ge\ c_8 M T_0/W .\qquad}
 \end{aligned}\tag{DAC64}
\]
\(\varepsilon=0\) 时略去其对数。常数可同时调小。若原来各段各自已有固定上下比，则在 \(k=o(M)\) 时还可略去 \(\exp(c_6 M/k)\) 那一项。这里 \(T\) 和 \(T_0\) 只在推导必要条件时使用。检验指定读数时的无号版本见下面 DAC72。

### 10.1　同一号图在小幅平移后仍读对

给除 DAC5 时间边网两半合计 \(V/8\) 根以外的全部原边，记为 \(W_\bullet\)，原号 \(A\) 已定。按 [DY35–36](../physical-energy180/README.md)、[DMO9–10](../physical-mode182/README.md) 的同一原边密度估计，写 \(m_\bullet=E[x\mid W_\bullet]\)。除 \(C e^{-cV}\) 外部外，条件密度 \(k_\bullet\) 有
\[
 \sup k_\bullet\le C,\quad
 \inf_{|v-m_\bullet|\le r} k_\bullet(v)\ge c e^{-C r^2},\quad
 \Pr(|x-m_\bullet|>r\mid W_\bullet)\le C e^{-c r^2}
                  \quad(1\le r\le c'\sqrt V).
 \tag{DAC65}
\]
核对末一项。在 \(|z|\le\sqrt V/4\) 的实倾斜中，DAC5 的变量改为 \(k_{a(1-z/\sqrt V)}\) 对应变量再除以 \(1-z/\sqrt V\)。小参数支撑有界，大参数在 \([1,2]\) 取分母下端，二阶矩一致有界。故中心对数矩母函数二阶导有常数上端，以 \(\pm c'' r\) 倾斜即得。密度的上下端沿 DY36 在倾斜均值处的 Fourier 反演，所需好根数与该式相同。本节不以 DAC7 的一个次密度下端代整份条件律。

给 \(|v|\le h,\ r+h\le c'\sqrt V\)，先删 \(|x-m_\bullet|>r\)，将余下 \(x+v\) 的密度和同处的 \(x\) 密度相除，按 DAC65 上端及下端得
\[
 \sup_{|v|\le h}\Pr(l(x+v)\ne A)
 \le Ce^{-cV}+Ce^{-c r^2}+C e^{C(r+h)^2}\delta .
 \tag{DAC66}
\]
这是每个固定位移的错率上确界，允许再对独立位移积分。没有把取上确界移入错号事件。由 DY103，\(T\le C(1+V/M^2)\)。取 \(r=c_7\sqrt T,\ 0<h\le r\)，固定 \(c_7\) 足够小，DAC66 右端一致至多 \(Ce^{-c_9T}\) 对某个 \(c_9>0\) 成立。所用中心半径最终至少一。

### 10.2　不丢质量的三角平滑

记 \(u_h\) 为 \([-h/2,h/2]\) 均匀密度，\(H_h=u_h*u_h\)，\(\mu^0_{W_0}\) 为整份条件半圈律。用 DAC9 的同一独立票，令
\[
  f_j^h=E[h_j(W_0)(\mu^0_{W_0}*u_h)*(\mu^0_{W_0}*u_h)],
           \qquad p^h=p*H_h=\sum_j f_j^h .
 \tag{DAC67}
\]
每个半圈各加独立均匀量，合计不超过 \(h\)。由 DAC66、\(\Pr(J\ne A)\le2\delta\)、DAC10 的同一计算，
\[
 \begin{aligned}
 \sum_j \|f_j^h-p^h{\bf1}_{E_j}\|_1&\le C e^{-c_9T},\qquad
 \int f_j^h=p_j,\\
 \sum_j \|f_j^h\|_{\cal A}
 &\le E\|\mu^0_{W_0}*u_h\|_2^2
    =\frac1h E(1-|\Delta|/h)_+=\frac M W R(h).
 \end{aligned}\tag{DAC68}
\]
末式先把平移过的两只均匀密度相乘积分，因两半条件独立，正是实际半圈差的三角均值。任意小的 \(h>0\) 都适用，不需为它另选格。

各拟合段 \(I_i\) 自两端各内缩 \(h\)，所余为 \(I_i^h\)，短段可空。在其中取 \(p_0^h=p_0*H_h\)，只用原来同段的值。回升倍数仍为 \(B_0\)，因每个位移都在同段用原方向不等式。若原有上下比则各段保留原上下比。总拟合误差至多 \(\varepsilon\)，卷积再限段直接积分即可。每段内缩 \(2h\) 的原拟合质量全部仍在 \(I_i^h\)。总共丢失的端部是至多 \(2k\) 段，总长至多 \(4kh\)。对该并集 \(D_h\) 用 [DY37](../physical-energy180/README.md)，其中比较半径取同一 \(r=c_7\sqrt T\)，必要时再缩小 \(c_7\)，得
\[
 \sup_{0<h\le r}\int_{D_h}p_0
   \le \varepsilon+C\left(\frac{k}{M}+\frac1T+e^{-c_9T}\right)=o(1).
 \tag{DAC69}
\]
所以所余质量最终至少 \(a/2\)，估计对整段 \(h\) 一致。

### 10.3　分层和低频

若 \(R(h)\ge T_0\) 已足。否则在 DAC26 的论证用 \(p_0^h,f_j^h\) 和 DAC68，阈值取 \(H=C_a T_0\)，得到
\[
 \int_{\{p_0^h>H/W\}\cap \bigcup I_i^h}p_0^h
 \le 3(\varepsilon+C e^{-c_9T})+\frac{5 R(h)}{2 H}.
 \tag{DAC70}
\]
低于 \(a/(16W)\) 的部分另丢至多 \(a/16\)。先选 \(C_a\) 大，余下至少 \(a/4\)。依 DAC26 后的上包络按二倍切段，段数至多 \(C_{a,B_0} k(1+\log T_0)\)。由 \(k=o(M)\) 和 \(c_6\) 固定充分小，符合 DAC19 对 \(a/4\) 和 \(\alpha=1/(2B_0)\) 的要求。若已有各段内上下比，则直接对 DAC69 所余各段用 DAC19，无需 DAC70 或切段。由 DAC21–24，左侧改用 DAC68，误差用 \(\varepsilon+C e^{-c_9T}\)，得到
\[
 R(h)\ge c\log\frac{c'}{\varepsilon+C e^{-c_9T}}\ge c'' T_0 .
 \tag{DAC71}
\]
这就是第一式。对第二式，以 \(h=r\) 在 DAC31 按 \(t/h\) 缩放，使用 \(\Phi\ge0\) 和 \(\Pr(|\Delta|\le h)\ge hMR(h)/W\)。所得积分下端仍为 \(c M T_0/W\)。

例如预先给定一列分辨率 \(h\ge1\)，若拟合条件成立，沿 \(Q\to0\) 要么 \(h>c_7\sqrt T\)，要么 DAC64 适用。因此在 \(R(h)=O(1)\) 时有
\[
 \boxed{\qquad Q\ge c\exp(-C h^2).\qquad}
 \tag{DAC72}
\]
若无这样的常数，可沿 \(T/h^2\to\infty\) 取列反证。这里的 \(h\) 可增长，右边也会下降。只报在某个增长宽度上同箱率小，不能将结论改成固定下降。\(h\) 有界时 DAC72 已是正下端。DAC57 中最窄的几个帐篷对 \(R(h)\) 的贡献会随 \(h\) 放宽而消失，\(1\le h\le c\sqrt{\log D}\) 范围内仍有 \(\asymp\log D\) 个更宽尺度各付常数。

## 11　加强到只需密度下端

第 3 节的两档估计可以不要有限上端。这个改动还能去掉 DAC64 的指数截断，并把 \(o(M)\) 段放到足够小固定倍数的 \(M\) 段。此节直接给较强版本，前面的有限格不等式及所列常数仍然成立。

### 11.1　只需测量谷底

给 \(a,c_0>0\) 固定，\(a\le1\)。取 \(k\) 个内部不交区间，并 \(D_0\)，总长 \(W\)，只要求
\[
 k\le aM/8,\qquad \int_{D_0}p_0\ge a,\qquad
 p_0\ge\lambda=c_0/W\ \text{在 }D_0\text{ 内几乎处处},\qquad
 \varepsilon=\int_{D_0}|p-p_0|.
 \tag{DAC73}
\]
不要求 \(p_0\) 任何上端、变化次数或单调性。可以取 \(p_0=\max(p,\lambda)\)，只付
\(\int_{D_0}(\lambda-p)_+\)。若已有 DAC25 的有界回升，就在每段按该节的上包络保留 \(P\ge a/(2W)\)，其余质量至多 \(a/2\)。所留每段 \(p_0\ge a/(2B_0 W)\)，段数没有增加。下文也允许 \(W\) 是总长的上端。

对非负连续可积的各 \(f_j\)，给一张可测分号 \(E_j\)，记
\[
 \int f_j\le 5/(4M),\qquad
 A_*=\sum_j\|f_j\|_{\cal A},\qquad
 e=\sum_j|f_j-p_0{\bf1}_{E_j}|{\bf1}_{D_0},\qquad
 \int e\le e_0 .
 \tag{DAC74}
\]
有仅依 \(a,c_0\) 的正数 \(c,C\) 使
\[
 \boxed{\qquad e_0\ge c\exp(-C W A_*/M),\qquad
 6Q+2b+\varepsilon\ge c\exp(-C W q/M).\qquad}
 \tag{DAC75}
\]
第二式取 DAC9–10，固定 \(B\) 上端计入常数。证明第一式分为局部和选点两步。

### 11.2　局部版本的两项改动

在 DAC12 中改用 \(g\ge1\)，去掉上界，取 \(l_0=1/4,l_1=3/4\)。这次取
\[
 d=8,\quad \theta=3/4,\qquad C_*=2^{12},\quad e_*=2^{-18}.
 \tag{DAC76}
\]
则 DAC13 成立，式中分子 \(\alpha\) 取一。只要重证 DAC14 中的单步下降，费用 \(1/16\)，因为 DAC17–18 对这组 \(d,\theta\) 可原样用。

第一项改动是同时比较 \(S_r f\) 与 \(S_{r/2}f,S_{r/8}f\)。只要任一次无穷范相差至少 \(1/16\)，按原来等分的滑动证明，在对应的二段或八段中取得下一段，误差均值放大至多八倍。下面都设两次差小于 \(1/16\)。令 \(J\) 为正中半径 \(r/8\) 的小段，\(d\mu=(1+f)\,dv\)。在原均值低的情形，\(E\) 在 \(J\) 内的 \(\mu\) 质量至少 \( (3/16-8\eta)|J|\)，因为 \(J\setminus E\) 的 \(f\) 积分至多误差积分。在原均值高的情形，\(J\setminus E\) 的长度至少 \( (3/16-8\eta)|J|\)，这是用 \(g\ge1\)。两者均超过 \( |J|/8\)。

第二项改动是取误差相对 \(\mu\) 的最大均值。具体记 \(e_I=|f-g{\bf1}_E|{\bf1}_I\)，从 \(J\) 删去凡有包含该点的区间 \(K\) 使 \(\int_K e_I>2^{11}\eta\mu(K)\) 的点。所删的 \(\mu\) 质量至多
\[
 \frac{6\int_I e_I}{2^{11}\eta}\le
 \frac{48}{2^{11}}|J|<\frac18|J|.
 \tag{DAC77}
\]
理由是以 \(v\mapsto\int_0^v(1+f)\) 作坐标，把 \(\mu\) 化为长度，误差化为 \(e_I/(1+f)\)。含指定点的任一区间包含在以该点为中心至多两倍长的区间内，再用 DAC15。没有把 \(\mu\) 当成有统一倍增常数的测度。

在上述所需一侧取一只留下的 Lebesgue 点 \(y\)。有 \(e_I(y)\le 2^{11}\eta(1+f(y))\)，系数至多 \(1/128\)。故低均值时 \(f(y)>3/4\)，高均值时 \(f(y)<1/4\)。以 \(y\) 为中心取 \(t=3r/4\)，该段含原中心半径 \(r/2\) 的段，又在 \(I\) 内。两种情形分别有
\[
 S_t f(y)\le 1/3\quad\text{或}\quad
 S_t f(y)\ge (2/3)(3/4-1/16)=11/24 .
 \tag{DAC78}
\]
高均值时用的是 \(S_{r/2}\) 的比较，不再按长度扣除边缘上可能极高的值。从 \(t\) 缩到零取相反一档，差至少 \(1/16\)。新段 \(K\) 上 \(\mu(K)\le(7/4)|K|\)，故 \(e_I\) 的长度均值至多 \(2^{12}\eta\)。这证明了单步下降，继而
\[
 \|f\|_{\cal A}\ \ge\ \frac{1}{256\log(2^{12})}
             [\log(2^{-18}/\eta)]_+ .
 \tag{DAC79}
\]

### 11.3　用两个端点找第一段

设 \(e_0>0\) 充分小，\(T_e=\log(1/e_0)\)。若 \(WA_*/M\ge T_e\) 已足。否则取 \(\eta=\sqrt{e_0}\)，从 \(D_0\) 删去所有含于某只误差均值超过 \(\lambda\eta\) 的区间之点，记删集为 \(N\)。沿用 DAC77 的长度版本。由 Fourier 反演及非负性有 \(\sum_j\int f_j^2\le5A_* /(4M)\)。故
\[
 \begin{aligned}
 |N|&\le 6\sqrt{e_0}/\lambda,\\
 \int_N p_0
 &\le e_0+\int_N\sum_j f_j{\bf1}_{E_j}
 \le e_0+\left(\frac{15\sqrt{e_0}}{2c_0}\frac{WA_*}M\right)^{1/2}
 \le a/4 .
 \end{aligned}\tag{DAC80}
\]
最后取 \(e_0\) 足够小，只依 \(a,c_0\)。利用了每个点仅取一号，故对 \(N\) 的 Cauchy 不多乘号数。另删零测例外。在剩余点上，若一段只见一号，整段所留质量至多该号 \(\int f_j\) 加本段误差。即使各段选相同号，所有这类段合计也只须付 \(5k/(4M)+e_0\le5a/32+e_0\)。因而见两号以上的段在所留点上仍有质量至少 \(a/2\)，见到的**不同**号至少 \(aM/4\)，用每号质量上端及一次总误差即可。

对每个这样的号 \(j\)，在同一段取读为 \(j\) 的留下点 \(y\)，另取读为其他号的留下点 \(z\)。有 \(f_j(y)/\lambda\ge1-\eta, f_j(z)/\lambda\le\eta\)。看两点间整段的 \(f_j/\lambda\) 均值。若它不超过 \(3/4\)，保留 \(y\) 端并向它缩短，反之保留 \(z\) 端并向它缩短。连续性总给一只均值 \(3/4\) 的子段。因保留一只好端点，这只事后选出的区间误差均值至多 \(\lambda\eta\)。全段 \(p_0/\lambda\ge1\) 几乎处处。于是 DAC79 给
\[
 \frac{W A_*}M\ge
   \frac{a c_0}{1024\log(2^{12})}
     [T_e/2-18\log 2]_+ .
 \tag{DAC81}
\]
这证得 DAC75。零误差用任意正上端趋零即排除。论证没有假设两点之间只见这两个号，也不需水平集有内点。

### 11.4　加强后的分辨率

在 DAC73 或 DAC25 上取 \(k\le c_1' M\)，其中 \(c_1'>0\) 仅依固定参数且充分小。沿 \(Q+\varepsilon\to0\)，有
\[
 \boxed{\quad
 \inf_{0<h\le c_7\sqrt T}R(h)\ \ge\ c'\min\{T,\log(1/\varepsilon)\},\qquad
 \int_{-1/(c_7\sqrt T)}^{1/(c_7\sqrt T)}\Phi(t)\,dt
 \ \ge\ c'\frac{M}{W}\min\{T,\log(1/\varepsilon)\}.
 \quad}\tag{DAC82}
\]
证明先按 DAC73 前后的截取把有界回升化为下端，再做 DAC67–69。内缩段上只用同段平移，故 \(p_0^h\ge c_0/W\) 仍成立。DAC69 右侧不必趋零，只需选 \(c_1'\) 使之最终小于当时正质量的一半，且所余段数符合 DAC73。对 \(f_j^h\) 用 DAC75 第一式，此时 \(e_0=\varepsilon+C e^{-c_9T}\)，\(W A_* /M\le R(h)\)。第二式沿 DAC71 后面同样缩放。无需另查上包络分层数。单峰精确情形可取 \(W=4\sqrt{\operatorname{Var}x}\)，必要条件中的增长就是完整的 \(\log(1/Q)\)，DAC57–59 给相同的量级。

## 12　用两半相反的真实倾斜检查反集中

第 6 节只用了总作用的一只圆盘。本节换成半圈差的另一只圆盘。两者方向不同。这里保留实测方差，控制特征函数相对二次项的**上偏离**，所以圆盘余项从四次开始，另给一个更小的裸盘。

记
\[
 \begin{aligned}
 D_\Delta&=E\Delta^2,\qquad G(z)=E e^{z\Delta}
 =\frac{\operatorname{Tr}\left[
 T(\beta(1-z/L^2))^{L/2}
 T(\beta(1+z/L^2))^{L/2}\right]}{Z_{\rm W}},\\
 G(it)&=\Phi(t)\ge0,\qquad
 0\le N(R)=\log G(R)\le P(R)/2,\qquad R>0 .
 \end{aligned}\tag{DAC83}
\]
这是同格两半给相反裸位移。\(G\) 为偶整函数，\(G(0)=1\)。记 \(a_\pm=E[e^{\pm R B_1}\mid W_0]\)，则 \(G(R)=E a_+a_-\)，\(E a_\pm^2=Ee^{\pm R x}\)，故 DAC83 来自 Cauchy。\(G\) 的根不与 \(F\) 的根混用。

### 12.1　单盘的四阶误差

取任意 \(R\ge1\)。在 \(|z|<R/2\) 内，每对根 \(\{z_j,-z_j\}\) 只取一只，按重数，写 \(\rho_j=|z_j|\)，\(c_j=\cos(2\arg z_j)\)。定义
\[
 A_2=\sum_{\rho_j<1/2}\frac{[1/\sqrt2-c_j]_+}{\rho_j^2},
 \qquad A_4(R)=\sum_{1/2\le\rho_j<R/2}\rho_j^{-4},
 \qquad B_4(R)=A_4(R)+43N(R)/R^4 .
 \tag{DAC84}
\]
内区只付离实轴超过 \(\pi/8\) 角的根。则
\[
 \boxed{\qquad
 0\le\Phi(t)\le
 \exp\left\{-\big(D_\Delta/2-A_2\big)t^2+B_4(R)t^4\right\}
       \qquad (|t|\le1/4).
 \qquad}\tag{DAC85}
\]
给出证明。令 \(J(z)=G(z)/\prod_{\rho_j<R/2}(1-z^2/z_j^2)\)。每个分母在 \(|z|=R\) 上模至少三，除根后 \(J\) 整，由最大模得整个闭盘 \(|J|\le G(R)\)。在 \(|z|<R/2\) 没有根，取 \(\log J(0)=0\) 的解析对数，偶且实系数。对每个 \(r<R/2\) 用 \(N(R)-\Re\log J\) 的非负性和均值 \(N(R)\)，再令 \(r\uparrow R/2\)，得
\[
 \log J(z)=\left(D_\Delta/2+\sum_j z_j^{-2}\right)z^2
             +\sum_{n\ge2}d_{2n}z^{2n},\qquad
 |d_{2n}|\le2N(R)(2/R)^{2n}.
 \tag{DAC86}
\]
故 \(|t|\le1/4\) 的余项模至多 \((128/3)N(R)t^4/R^4\)。在 \(|z|=R/2\) 上有根也不影响逐半径取限。

对每个已除的根，置 \(u=t^2/\rho_j^2,\ c=c_j,\ d=\max(c,1/\sqrt2)\)。回乘在对数模内超过已付二次项的量为
\[
 \tfrac12\log(1+2cu+u^2)-cu
       \le (d-c)u,\qquad
 \tfrac12\log(1+2cu+u^2)-cu\le u^2/2 .
 \tag{DAC87}
\]
第一式用 \(1+2cu+u^2\le1+2du+2d^2u^2\le e^{2du}\)，第二式用 \(\log(1+v)\le v\)。零处按负无穷。内根用第一式，外根用第二式，得 DAC85。其实 DAC84 的 \(A_4(R)\) 可以乘 \(1/2\)，也可按所验的频率逐根取两项中较小者。

### 12.2　真实可付量及逆向

若 \(D_\Delta\ge1\)，有某个 \(R\ge1\) 和固定 \(\xi>0\) 满足
\[
         A_2\le (1/2-\xi) D_\Delta,\qquad B_4(R)=O(D_\Delta),
 \tag{DAC88}
\]
则 \(\Phi(t)\le e^{-\xi D_\Delta t^2/2}\) 在固定短频段成立。按 DAC31 对此段缩放，\(q\le C/\sqrt{D_\Delta}\)。所以在 DAC73 且 \(\varepsilon=o(1)\) 下，只要
\[
                 W=O(M\sqrt{D_\Delta})
      \quad\text{并有 DAC88，就有}\quad\liminf Q>0.
 \tag{DAC89}
\]
单峰时，按 DAC27–28 可令第一项由 \(B_{\rm opp}=O(M^2(1+\sigma^2))\) 给出。若 \(D_\Delta<1\) 而 \(W=O(M)\)，直接用 DY103 即够。

这里圆盘可由原斜率给定。无源单面矩下令 \(a_\beta=1\)，若另接 DAC43 的 DA1 则取 \(a_\beta=\eta_\beta\)。令
\[
 R_\Delta=\max\left(1,\left(\frac{L^2 a_\beta}{D_\Delta}\right)^{1/3}\right),
 \qquad
 \frac{N(R_\Delta)}{R_\Delta^4}=O(D_\Delta).
 \tag{DAC90}
\]
确实 \(1\le R_\Delta\le L^2/2\) 在充分晚的格成立，DAC43 或其前面的上端给右式。只须查到相反裸位移半径 \(\beta R_\Delta/(2L^2)\) 的零点，余项上端来自实轴。立方根源于已把二次项固定为实际 \(D_\Delta\)。没有对两个复耦合各建一套热表。

还可用 DAC82 加强逆向。在该式前件及 \(W=O(M\sqrt{D_\Delta})\) 上，沿 \(Q+\varepsilon\to0\)，由 DY103 有 \(D_\Delta\gtrsim T\to\infty\)。取 \(R_\Delta\) 如 DAC90。必有
\[
 \boxed{\quad
 \liminf\left[\frac{A_2}{D_\Delta}
    +\frac{A_4(R_\Delta)}{c_7^2D_\Delta T}\right]\ge\frac12 .
 \quad}\tag{DAC91}
\]
否则沿一子列小于 \(1/2-\xi\)。在 \(|t|\le1/(c_7\sqrt T)\) 内，DAC90 的余项在二次项系数中只占 \(O(D_\Delta/T)\)，故 DAC85 给 \(\Phi(t)\le e^{-\xi D_\Delta t^2/2}\)。积分至多 \(C/\sqrt{D_\Delta}\)，与 DAC82 发散的额外因子矛盾。这一结论允许 \(\varepsilon\) 任意慢地消失。若内根有固定比例余量，则外根四次逆幂和至少是 \(D_\Delta\log(1/Q)\) 阶。也可用 DAC87 的 \(1/2\) 再改系数。DAC91 没有声称目标 \(SU(2)\) 的两类根已经稀少。

### 12.3　两个独立核查

半圈各自为独立和、每项在 \(0,b_j\) 取值，后者概率 \(p_j\)。则
\[
 G(z)=\prod_j(1-p_j+p_j e^{b_jz})(1-p_j+p_j e^{-b_jz}),
 \qquad
 z_{jm}=\frac{\log((1-p_j)/p_j)+(2m+1)\pi i}{b_j},
 \quad m\in\mathbb Z .
 \tag{DAC92}
\]
取根列表 \(z_{jm}\) 本身，每一项已对应一对。\(p_j=1/2\) 时 \(m\) 与 \(-m-1\) 给一对的两份重数，不能去重。此例给 DAC83 末项等号和 DAC85 的可穷举比较。

再给一半的条件律以概率 \(1/2\) 为定值、另 \(1/2\) 为方差 \(s^2\) 的中心高斯，两半共享这个选择，给选择后独立。此时 \(D_\Delta=s^2\)，\(G(z)=(1+e^{s^2z^2})/2\)，\(N(R)\le D_\Delta R^2\)，而 \(\Phi(t)\ge1/2\) 恒成立。内根的 \(c_j=0\)，按 \(\rho_j^2=|2m+1|\pi/s^2\) 得 \(A_2/D_\Delta\) 随 \(s\) 以对数发散。给每半另加独立单位高斯也保留固定频段上的正下端。这个对照说明只取实轴增长上端不能代替 DAC84 内根费用。它不满足原 Wilson 面结构。

## 13　直接交换原三数中的两种位置

现在不用 DAC46 的条件分位数，严格取 [DTX26–31](../physical-twist183/README.md) 的原三数、四数。同一根上保留 \(B_1,B_2\)，再给 \(W_0\) 独立补 \(B_3\)，需要四数时再补 \(B_4\)。取两根相互独立，所有交换都从这同一对根开始。记
\[
  f_{ij}=l(B_i+B_j),\quad p_\circ=\sum p_j^2,\qquad
  D_{3,i}=\frac{dP}{dP_i}\quad (i=1,2,3).
 \tag{DAC93}
\]
\(P\) 是两根三数的原律，\(P_i\) 只交换第 \(i\) 个数。交比在两律之和下取密度比，分母零按正无穷。故每只 \(D_{3,i}\) 都是 DTX26 的原三数交比，只改变一个位置。以下不假设原壳与这些数的联合律有密度。

### 13.1　同一个交叉和不能同时解释成两个不同号

对任意 \(i\ne j\) 和任意 \(a,b>0\)，有限格上有
\[
 \boxed{\quad
 \Pr(D_{3,i}\le a,\ D_{3,j}\le b)
  \le p_\circ+8\delta+(a+b)(8\delta^2+4p_{\max}\delta).
 \quad}\tag{DAC94}
\]
不出现 \(a/M\) 或 \(b/M\) 的单独费用。只用给端片的独立和原号逐对错率，不需要密度条件或短时热表。

只证 \(i=1,j=2\)。先要求每根三个 \(f\) 全相同。每根失败至多 \(3\delta\)，因为任两者借共同半圈原号比较，错至多 \(2\delta\)，三者不全同时至少两对不等。要求两根的同号值 \(c,d\) 互异。原来两份 \(f_{12}\) 相同的概率至多 \(p_\circ+2\delta\)，用 \(A_1,A'_1\) 比较。至此合计已付 \(p_\circ+8\delta\)。

令 \(u=l(B'_1+B_2)\)，\(v=l(B_1+B'_2)\)。交换后的每根各读两个号，第一个用未交换的两个数，第二个用新第一、第二数。四项如下
\[
 \begin{array}{c|cc}
     &\text{左根}&\text{右根}\\ \hline
     \text{交换一}&(c,u)&(d,v)\\
     \text{交换二}&(c,v)&(d,u)
 \end{array}\tag{DAC95}
\]
把下列任一情形称作该行异常。其一是两根各自的两个号都不等。其二是某一根的两个号不等且它的第二个号等于另一根的第一个号。若 \(u\in\{c,d\}\)，两行中总有一行出现第二种。若 \(u\) 两者皆非，交换一的左根和交换二的右根都错。因 \(v\) 不可能同时等于 \(c,d\)，至少一行出现第一种。

把给定一行所读的交换后记录放回两独立原三数的律。任一根两号不等至多 \(2\delta\)，故第一种至多 \(4\delta^2\)。第二种利用另一根独立，第一个号的单点质量至多 \(p_{\max}+\delta\)，两种位置总计至多 \(4\delta(p_{\max}+\delta)\)。在 \(P_1\) 下重新交换一恰回原律，\(P_2\) 同理。对相应事件分别用 \(P\{D_{3,i}\le a,\ E\}\le aP_i(E)\)，得 DAC94。没有在两项分别取不同的第二根。

### 13.2　同两根、两只原壳和至多四个半圈数

记 \(D_{3,\mathrm{med}}\) 为三种 \(D_{3,i}\) 的中位数。DAC94 及三对并集给
\[
 \Pr(D_{3,\mathrm{med}}\le k)
 \le p_\circ+8\delta+6k(8\delta^2+4p_{\max}\delta),\qquad
 \frac{1}{Q(Q+M^{-1})D_{3,\mathrm{med}}}=O_{\Pr}(1)
                                  \quad(Q\to0).
 \tag{DAC96}
\]
首两项只付一次，因为三个 \(f\) 在每根全同且两根号不同是共用的好事件。若某个固定 \(k\) 的中位数下尾有正质量，已经够给 \(Q\) 正下端。单项仍可能保留 [DTX39](../physical-twist183/README.md) 的 \(16/729\) 重叠。取两种**不相同**位置是这里的关键。

四个数全取时，任取三个照此计算，令 \(D_3^-\) 为四只中位数之小者。取任一两两分组，用两只和的联合表交换后一只和，记三种分组交比之小者为 \(D_4^-\)。取 \(k\ge1\)，DTX31 由两报告给
\[
 \Pr(D_4^-\le k)\le3[p_\circ+4(2+\sqrt k\,p_{\max})\delta],\qquad
                    \frac{M^2}{Q^2 D_4^-}=O_{\Pr}(1)
                                      \quad(Q\to0).
 \tag{DAC97}
\]
同一组三个数也可以取两只和 \(B_1+B_2,B_1+B_3\)，用 \(A_1\) 为共同真号，两报告各错至多 \(\delta\)。按 [DMO20](../physical-mode182/README.md) 同样给 \(M^2/Q^2\) 尺度。这是直接交换**一只和**，与 DAC93 交换单个半圈数不同。共同的 \(B_1\) 没有在和交换后保持不变。

仍在同一对原根，第一壳和给各自截面的第二壳用 DAC55 的 \(D_1,D_2^\times\)。按 BR27 及有限并集，
\[
 \boxed{\quad
  \frac{M^4}{D_1D_2^\times}\,
  \max\left\{
   \frac1{Q(Q+M^{-1})D_3^-},\
   \frac{M^2}{Q^2 D_4^-}
  \right\}=O_{\Pr}(1)\qquad(Q\to0).
 \quad}\tag{DAC98}
\]
只存三数时保留第一项，换成那一只中位数。这里将同场紧性相乘，不用各检验独立。因括号中两种尺度相对 \(1,M^2\) 都发散，若以下任一项有固定正下极限，就排除 \(Q\to0\) 的子列
\[
 E\min\left(1,\frac{C M^4}{D_1D_2^\times D_3^-}\right),\qquad
 E\min\left(1,\frac{C M^6}{D_1D_2^\times D_4^-}\right)
                         \qquad(0<C<\infty).
 \tag{DAC99}
\]
DAC98 的跨表合并只用了各自的紧性，单有各自上尾的代价也未必能付 DAC99。DAC49–55 则是另一种同场抵消，标量按本行 \(U\) 重解，才同时得到其后验费用。三数结论 DAC94、96 本身无需壳。离散报告先各自取原半圈的箱号再加，用 DTX34 的错率上端替代 \(\delta\)，\(p_\circ,p_{\max}\) 均保持真实先验。两交换必须继续用完全相同的加法、分箱和读号规则。

## 14　复算与边界

从项目根运行

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-action184/check.py --lean
~~~

[check.py](check.py) 使用 Python 3、NumPy 和项目既有的 Lean 4.32.0 与 Mathlib 缓存。只构造确定性输入，没有生产链、下载或持久输出。[Audit.lean](Audit.lean) 复核 128 条有限代数、有限和及逻辑引理，逐条检查公理只用标准清单。其中包括抽象尺度迭代、单频势函数及求和、两次核收缩、密度下端版的加权误差、四阶角权及 DAC95 的交叉冲突。连续 Haar 条件律、最大均值、Fourier 反演、解析延拓、正传递和限序由正文证明或所引同史前件承担。

| 范围 | 确定性复算 |
|---|---|
| DAC1–10、30–33 | \(8^4\) 四元数格的 24,576 张面、16 种反射、2,048 个半圈星和 2,105 个壳位置。3,507 项单根积分比较、255 个均匀和峰高、1,829 项差核比较、192 个有限循环 Fourier 范数和 32 张带号表。 |
| DAC11–29 | 230 次有理数连续缩段、10 次均值相等的分支、325,325 次单频比较、4,088 个区间覆盖串和 27 组精确费用。 |
| DAC31、34–44 | 穷举 217,059 条带权闭路，99 次复核比较、27 次实压强积分及相反倾斜上端。41 个零点已知的圆盘按重数核 598 个根。 |
| DAC45–56 | 10 张条件分位表，389,232 个共同起点，40 次限制矩、640 组两门槛。在精确分数上生成条件行及私秩，再计算两张表的同根交比。 |
| DAC57–62 | 1,320 个帐篷结点或段中点、96 组精确后验亏损和矩。四向平坦角、48 组自由场及共形、临界热宽、紫外双模比较。 |
| DAC63–82 | 144 组分数上的三种同箱计算，1,756 个三角尺度，2,288 次平移误差。9,828 组加权覆盖、36 次高至 \(10^{50}\) 的尖峰换档、108 组精确费用。 |
| DAC83–92 | 63 只相反裸倾斜对照盘、1,402 对根、6,363 次四阶余项与 59,302 次角权比较。 |
| DAC93–99 | 穷举 22,308 种异号冲突、184,626 个含位置选择的双根起点、576 组双阈值和 48 组四半报告比较。 |

本机等式浮点比较的最大误差约 \(5.81\times10^{-13}\)，来自真实二阶差的有限表积分。误差按绝对值除以一与参照最大模中的较大者。分数及整数比较无舍入。小表只核相应步骤，没有替代指定物理历史上的 \(q\)、谷底欠量、真实热容、两种盘内根、壳交换或 \(C_h(m_A)\) 的估计。
