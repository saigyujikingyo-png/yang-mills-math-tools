# 第 200 轮　同一只未切原圆上的两时刻与低谱

2026-12-21。狄拉克路，式号 DPE。接[本轮输入](../physical-memory200/INPUT.md)、[DAP1–16、61–71、88–106](../physical-aperture199/README.md)、[PA50–60](../physical-pairing199/README.md)、[DDR48–66](../physical-drift198/README.md)。全篇用普通圆，**不用 PA2**。

**结论。** 在一只平稳的普通 Wilson 圆上，按原作用以单位系数更新全部边。只读一张指定空间片在辅助时间 \(0,s\) 的点规轨道，记成 \(x,x'\)。用原物理传递整整一圈的开配分 \(W_N\) 计算
\[
 A(x,x')=\frac{W_N(x,x')}{\sqrt{W_N(x,x)W_N(x',x')}}.
\]
它取值于 \((0,1]\)。DPE31 给出逆幂矩，费用只含缩短一小段后的热迹比。下面分清普通正峰和热秩无界两项检验。

* 当 \(0<s\le2^{-25}N^2\) 时，普通正峰的共同子列上，真正两时刻的信息密度至少 \(cT\)，失败率至多 \(C e^{-cT}\)。两片可沿物理时间错开至多 \(\lfloor N/750\rfloor\) 步。DPE35–38 先给 \(2^{-30}N^2\) 以内较大的信息下界，DPE92–96 再扩大时段。检验只需原物理核，毋须知道辅助热核。DPE39–42 还给两次独立实验、四份原开配分、无量纲固定阈值的双向判别，无峰时失败率的极限恰为 \(1/k_*\)。
* 每个固定正的 \(s/N^2\) 都能检出热秩无界支，固定 \(T=1\) 即够。此处有双向判别。DPE43–46 还给随热秩增长的时长。一般正峰可包含有界热秩，较长时长的结论只用于指明的分支。
* DPE47–54 把普通正峰压到**两种低谱都有贡献的方向**上。物理片能量只取 \(-N\log z_i\le CT\)，整圆辅助生成元只取 \(N^2\lambda_j\le CT\)，二者重叠阵仍须有指数多个奇异值平方不小于 \(e^{-CT}\)。允许把片限制到任意固定正质量的集。这里的 \(T\) 是管长，先逐盒取原限。
* §10 在 \(T=1\) 的同一只盒上换轴，读时间长一的标准圆。沿热秩 \(X\to\infty\) 的列，取 \(N\) 为新时间轴的格数，任意两处单片的 \(A\) 在 \(s=o(X\log X\,N^2)\) 内趋一。即使 \(s=cX\log X\,N^2\)，对任意固定 \(c>0\) 仍有正比例的信息下端。近乎全部 \(X\) 个物理方向到全平移不变辅助低谱的投影接近等距。沿其中一列，物理能窗能收缩到离零的正数。
* §11 给只报符号的版本。辨认 \(M\) 份独立启动中的真来源时，无界热秩支用 \(O(\log M)\) 位就能保住正得分，位数的阶也必需。对一般正峰，给定任意 \(\zeta>0\)，可在某个固定正辅助时长系数上只报 \(e^{\zeta T}\) 位以内，固定随机方向后的打分核也有此秩上端。共用的随机方向表及谱计算另计。

DPE31 的证明在积分里增一个辅助片值。它只给定窄带后按原条件律抽，冷却中不动，最终严格积掉。整个试验无需补圆，绝不冻结任何一根原边。尚未由真实四维作用给出所需的反向物理估计。

## 1　输入和两张真片

沿 [FN1、32b](../physical-front164/README.md)、[普通 S1 全尾](../physical-spectra116/RECORDS.md) 的同一四维各向同性基本表示 \(SU(2)\) Wilson 历史、指定支撑相、正边概率 Haar、反向取逆、每张正面一次、半迹、共同四体积减法与完整 Gauss 正热谱。全部整数重数、平移标记、通量与真实换轴均保留。固定有限物理前缀的长度、分点、整数步与误差，先在每个原外盒按原提取加细，再按原提取扩外盒。只在得到的同一实表上增物理层 \(m\)，最后增整数 \(T\)。有限格新读数无极限时取同序上、下极限。

以 \(u_m=2^m u_0\) 为单位，周期为 \((4,T,8,32)\)，第一周的格数 \(N\) 满足 \(8\mid N\)。一步核含半磁权和点规投影，除以本空间的首根，记 \(S\)。以 \(dx\) 为单片 Haar 底，在整步上设
\[
 K_j=\operatorname{Tr}S^j,\quad d_j(x)^2=S^j(x,x),\quad
 K=K_N,\quad R=K_{N/2}/K,\quad L=\log K,\qquad
 \pi(dx)=d_N(x)^2 dx/K .
                                                                  \tag{DPE1}
\]
下文积分也适用于片轨道，核在两个端点分别点规不变。以 \(\mathcal P\) 表示整圆真实律，\(X_j\) 是位置 \(j\) 的空间片。整圆辅助扩散取平稳启动，生成元和型记为
\[
 P_s=e^{-sG},\qquad G=\beta^{-1} d_{\mathcal P}^{*}d,\qquad
 \Gamma(f)=\beta^{-1}|\nabla f|^2,\qquad
 (U,V)=(X_k(\omega_0),X_0(\omega_s)).
                                                                  \tag{DPE2}
\]
各边用单位三球度量，包括时间连接键。\(k\) 是本节物理格位移，允许为负。无峰时的整数热秩在 §6 另记为 \(k_*\)。有限原格的全边扩散在连通紧群的乘积上椭圆，原密度严格正且光滑，所以正时有严格正的热核，零能空间只有常数。两片的真联合相对 \(\pi^2\) 的对数密度记 \(\imath_s^{(k)}\)，只在 \(s>0\) 使用。由可逆性，也可从同一完整的启动值分别独立走 \(s/2\) 再读这两处。若先各自按带补圆，起点联合就会不同，不能用 DAP103 的密度代替 DPE2。

给 \(1\le b\le N/4,\ |k|\le b\)，定义
\[
 \begin{split}
 w_k(x,y)&=\frac{K S^{N/2-k}(x,y) S^{N/2+k}(x,y)}
                    {d_N(x)^2d_N(y)^2},\\
 A_k(x,x')&=\int\sqrt{w_k(x,y)w_0(x',y)}\,d\pi(y),\qquad
 A_0(x,x')=A(x,x')=\frac{S^N(x,x')}{d_N(x)d_N(x')}.
 \end{split}                                                       \tag{DPE3}
\]
\(w_k\) 是 \(X_k\) 与 \(X_{N/2}\) 的普通静态密度。\(A_k\) 是两份条件律的亲和度。它们均按同一个 \(y\) 底计算。整圈核 \(W_N\) 中首根因子在 \(A\) 中消去。对任何独立的两份报告，
\[
           0<A_k\le1,\qquad \int A_k\,d\pi^2\le 1/K .
                                                                  \tag{DPE4}
\]
确实，\(\sqrt{w_k}\) 在 \(L^2(\pi)\) 上的核算子，移到 Haar 底后由两个整步核之和除以 \(2\sqrt K\) 逐元支配。故范数至多 \(K^{-1/2}\)，对两个核都作用于常数一再作内积即可。

物理两支用到的输入如下。令 \(b_m=u_m^4 P(\infty,u_m,u_m,u_m)\)。若 \(\limsup_m b_m>0\)，由 DAP9–13 有同一条层子列和 \(\gamma>0\)，对充分大固定 \(T\)、子列足够晚的层与充分细相容格，
\[
                  L\ge \gamma T,\qquad R\le K^{10}.
                                                                  \tag{DPE5}
\]
不必先知道热秩有界还是无界。[DDR58–60](../physical-drift198/README.md) 另给所有层在原限后 \(\log R\le C T\)。若 \(b_m\to0\)，用 [L1](../physical-scaling115/CLOSE.md) 所列全部前提及 DAP14，每个固定 \(T\) 上
\[
           \lim_m\lim_{\rm orig}K=k_*<\infty,\qquad
           \lim_m\lim_{\rm orig}R=1,
                                                                  \tag{DPE6}
\]
其中 \(k_*\) 是同一正整数。本文有限格逆幂估计不预设这两支。

## 2　在换底中只加一张不动的片

### 2.1　保留真实整圆

写 \(g_*=N/2-b,\ d=d_{2g_*},\ r=K_{N-2b}/K\)。在 \([-b,b]\) 上取整段开权 \(\mathcal W\)，含全部内部边和端片半磁权，每步仍除首根。两端 \(x_-,x_+\) 的核为 \(S^{2b}\)。从独立底 \(Q=\mathcal P(d\omega)\pi(dy)\) 出发，\(y\) 仅是积分坐标。定义
\[
 \begin{aligned}
 B&=\frac{d(x_-)d(x_+)}{S^{N-2b}(x_-,x_+)},\qquad d\rho=B\,dQ,\\
 Z_\pm&=\frac{K S^{g_*}(x_\pm,y)}{d(x_\pm)d_N(y)},\qquad
 h=B Z_+Z_-/K,\qquad dP=h\,dQ .
 \end{aligned}                                                     \tag{DPE7}
\]
在 \(\rho\) 下，段与 \(y\) 的边缘为 \(d(x_-)d(x_+)\mathcal W\,\pi(dy)/K\)。段外给定段后的条件核和 \(Q\) 相同。由正核的对角 Cauchy、热迹对数凸和 \(\|S\|=1\)，
\[
  B\ge1,\qquad
 1\le a:=\|\rho\|=K^{-1}\langle d,S^{2b}d\rangle
      \le r\le R^{4b/N},\qquad
 \int h(\omega,y)\,d\pi(y)=1 .
                                                                  \tag{DPE8}
\]
末式积掉两个 \(S^{g_*}\)，正好还原 \(S^{N-2b}\)。故 \(P\) 的完整 \(\omega\) 边缘仍是 \(\mathcal P\)，给原段后 \(y\) 的条件律是另一份 \(X_{N/2}\) 的真实条件律。它与原场保留着的 \(X_{N/2}(\omega)\) 是给段后的两次条件抽取，通常不相等。后续在 \(P,Q\) 下按同一 \(P_s\) 演化原整圆，\(y\) 不动。含全部辅助路径时两律密度比始终是**启动时**的 \(h\)。

### 2.2　任意起读位置的费用

给 \(X_k=x,y\) 后，段内左右两侧在 \(\rho\) 下条件独立，向两端的条件均值是
\[
 H_{\pm,k}=S^{b\mp k}d,\qquad
 m_{\pm,k}=E_\rho[Z_\pm\mid X_k=x,y]
      =\frac{K S^{N/2\mp k}(x,y)}{H_{\pm,k}(x)d_N(y)}.
                                                                  \tag{DPE9}
\]
条件期望按归一化后的 \(\rho\) 取，外层积分保留原质量。也覆盖 \(k=\pm b\)。逐坐标把 \(S^{b\mp k}\) 作用到向量列 \((z_i^{g_*}\phi_i)_i\)，用核非负、范数三角及同点谱和的 Cauchy，得到
\[
 H_{\pm,k}\ge d_{N\mp2k},\qquad H_{+,k}H_{-,k}\ge d_N^2,\qquad
                  m_{+,k}m_{-,k}\le K w_k .
                                                                  \tag{DPE10}
\]
仅系数列中用了谱表示。由 DPE7–8 及逐个 \(x_\pm\) 积掉 \(y\)，
\[
     E_P B=a,\qquad \int Z_\pm^2 d\rho=K a,\qquad
     \int m_{\pm,k}^2d\rho\le K a .
                                                                  \tag{DPE11}
\]
写 \(\mathcal C_k=(X_k,y)\)。以下一步允许在非中心位置用不同的两份条件均值。
\[
 \begin{aligned}
 E_P\sqrt{Z_+/m_{+,k}}
 &=K^{-1}\int m_{-,k}
       \frac{E_\rho[Z_+^{3/2}\mid\mathcal C_k]}{\sqrt{m_{+,k}}}\,d\rho\\
 &\le K^{-1}\int m_{-,k}
       \sqrt{E_\rho[Z_+^2\mid\mathcal C_k]}\,d\rho\le a,\\
 E_P(h/w_k(X_k,y))^{1/5}&\le a .
 \end{aligned}                                                     \tag{DPE12}
\]
末行用 \(h/w_k\le B(Z_+/m_{+,k})(Z_-/m_{-,k})\) 和 Hölder，三个指数为 \(5,5/2,5/2\)。中心位置两份均值相同，记成 \(m=m_{\pm,0}\)，可直接积掉另侧，
\[
        \int m^2d\rho=K,\qquad E_P(Z_\pm/m)=a.
                                                                  \tag{DPE13}
\]
这里 \(m\) 只在中间核计算中表示条件均值，与物理层标分开。

## 3　把全部梯度费用放在加权底下

### 3.1　桥鞅与随时间减小的幂

从中片 \(X_0\) 向两个方向各读 \(b\) 步，给定同一个 \(y\)。每步按 [DAP37、63、67](../physical-aperture199/README.md) 插入电面高斯桥。反向时连接键取逆。四元数列的两端为前片空间单边 \(c\) 和经时间键搬回的后片空间边 \(c'\)，电面作用含 \(\beta |c-c'|^2/2\)。给原边后，插值坐标在步内位置 \(u\) 上为
\[
 z=(1-u)c+uc'+\sqrt{u(1-u)/\beta}\,G_0,\quad
 Z_{\pm,j,u}=E_\rho[Z_\pm\mid\mathcal F_{\pm,j,u}],\qquad
 \ell_{\pm,j,u}=\log Z_{\pm,j,u}.
                                                                  \tag{DPE14}
\]
\(G_0\) 是该时刻的标准高斯。多时刻用同一组实际布朗桥。过去包括 \(y\)、起点、该方向已读原片及桥，连接键可到步末才公开。临时省略方向号。在步内，过去因子只到当前 \(z\)，故 \(Z_{j,u}=q_u^*/q_u\) 只看 \(z,y\)。这里 \(q\) 是未来权，\(q^*\) 为未来再乘 \(Z_\pm\) 的权，两者都满足后向热方程。每张有限原格上 \(Z_\pm\) 严格正且有上下界，条件均值也如此。这次直接使用对数。

在每步只取 \(I=[1/16,15/16]\)，长度 \(l=7/8\)。把所有 \(I\) 顺次接成单位区间，在其中令
\[
 v=\frac{j-1+(u-1/16)/l}{b},\quad
 q(v)=1-3v^2+2v^3,\quad w(v)=-q'(v)=6v(1-v),\quad
 w(v)^2\le12q(v)(1-q(v)).
                                                                  \tag{DPE15}
\]
末式因 \((1+2v)(3-2v)\ge3\)。区间外将 \(q(v)\) 保持为前一段终值。下文 \(q(v)\) 表确定的幂，\(q_u,q_u^*\) 表两份未来权，二者无关。给定原边和 \(y\) 后对全部桥取期望 \(E_{\rm br}\)，定义
\[
 \Psi_\pm=\frac1{bl}\sum_{j=1}^b\int_I w(v)\ell_{\pm,j,u}\,du,\quad
 \Phi_\pm=E_{\rm br}\Psi_\pm,\quad F_\pm=e^{\Phi_\pm},\qquad
                         g=F_+F_-/K .
                                                                  \tag{DPE16}
\]
\(g\) 只用来换底，无须归一化。关键在于同一幂从一连续降到零。置 \(D=\partial_u+\Delta_z/(2\beta)\)，\(c_u=q(v)\)，则
\[
 D(q_u^{\,1-c_u}(q_u^*)^{c_u})=
 \left(c'_u\ell_{j,u}
       -\frac{c_u(1-c_u)}{2\beta}|\nabla_z\ell_{j,u}|^2\right)
            q_u^{\,1-c_u}(q_u^*)^{c_u}.
                                                                  \tag{DPE17}
\]
质点的热卷积率为 \(1/(2\beta)\)。在 \(I\) 上两对数导数相减后，线性的 \(z\) 部分抵消，剩下的是两个有界末端均值之差乘 \(\beta/(1-u)\)。故式中势在每个有限格有界。给定中片及 \(y\) 后，对各臂分别有
\[
 E_\rho\left[
   \exp\left\{\Psi_\pm+
    \frac1{2\beta}\sum_j\int_I q(v)(1-q(v))|\nabla_z\ell_{\pm,j,u}|^2du
             \right\}\Bigm|\mathcal C_0\right]\le m .
                                                                  \tag{DPE18}
\]
确实，在一个收费区间内，增量高斯核乘未来 \(q\) 的比就是原桥的条件转移。将 DPE17 中括号取负，沿路径积分并指数化，乘上区间末 \(Z^{c}\) 后的条件期望等于区间初 \(Z^c\)。这可对有界势在有序单纯形展开，余项受指数级数支配。在收费区间之间幂固定，\(Z^c\) 由条件 Jensen 是超鞅。由右向左接起来，末幂为零、初幂为一，得到 DPE18。两端幂的选择使右端恰为 \(m\)，没有换成独立底上更大的高阶矩。

### 3.2　原四维单位阵的常数

对每一步先给原边，按 DPE14 的固定标准高斯卷去桥噪声。卷后函数在旧片顶点的同时点规变下不变，因为未来原权和末端 \(Z_\pm\) 不变，高斯等变，\(y\) 可留在自己的规轨道上。其对插值均值的导数记 \(D_j\)，有 \(|D_j|^2\le E_{\rm br}|\nabla_z\ell|^2\)。沿用 [DDR65](../physical-drift198/README.md)，令 \(J_c,J_{c'}\) 为两列上旧片点规变的无穷小作用。则
\[
 D_j((1-u)J_c+uJ_{c'})=0,\qquad
  |D_j u J_{c'}|^2\le12\min(u,1-u)^2 |D_j|^2 .
                                                                  \tag{DPE19}
\]
单根时间键的变化以端点变换作用于搬回的后一列，每根空间边两个端点，每点六条邻边，给出十二。反向臂的键变换等距。两臂合并时，每张片只在至多两步作前或后片，中片也恰好出现两次。故在固定 \(u\) 的和上，空间梯度付 \(2((1-u)^2+u^2)\)，时间键只进自己的一步，合计
\[
 2((1-u)^2+u^2)+12\min(u,1-u)^2\le4,\qquad
 \Gamma(\log g)\le
   \frac{4}{b^2 l\beta}\sum_{\pm,j}\int_I
                   w(v)^2 E_{\rm br}|\nabla_z\ell_{\pm,j,u}|^2du .
                                                                  \tag{DPE20}
\]
最后在 \(I\) 上用了积分 Cauchy。取 \(\kappa=b^2/128\)，因 \(4\cdot12/(128l)\le1/2\)，DPE15–20、条件 Jensen 及 \(\rho\) 下两臂条件独立给
\[
 \boxed{\quad \int g\exp\{\kappa\Gamma(\log g)\}\,dQ
      \le \int g\exp\{\kappa\Gamma(\log g)\}\,d\rho
      \le K^{-1}\int m^2d\rho=1 .\quad}
                                                                  \tag{DPE21}
\]
式中积分给 \(y\) 静态底，求导仅对 \(\omega\)。漂移始终取原整圆的 \(G\)。若按不加权的指数矩换底，通常会重新付一次 \(\log K\)。

### 3.3　两端的静态差额

按 DPE7，在 \(P\) 下给定 \(\mathcal C_0\) 及一侧已读部分，另一侧的 \(Z\) 变成 \(m\)，本侧末权变成 \(Z_{\pm,j,u}\)。所以
\[
 E_P(m/Z_{\pm,j,u})=1,\qquad E_P(m/F_\pm)\le1,\qquad
                \int h^{6/5}g^{-1/5}\,dQ\le a^{3/5}.
                                                                  \tag{DPE22}
\]
中式用归一化的 \(w(v)\,dv\) 和桥条件期望作 Jensen。末式将 \(h/g\) 分成 \(B,Z_+/m,Z_-/m,m/F_+,m/F_-\) 五项，用 DPE11、13 及 Hölder。反过来，\(E_\rho[F_\pm\mid\mathcal C_0]\le m\)，且 \(E_\rho[F_\pm^2\mid\mathcal C_0]\le E_\rho[Z_\pm^2\mid\mathcal C_0]\)，由桥 Jensen、鞅和凸性得到。两侧条件独立给
\[
 \begin{aligned}
 \int g^{3/2}w_0(X_0,y)^{-1/2}\,dQ
 &\le K^{-1}\int (F_+F_-)^{3/2}/m\,d\rho\\
 &\le K^{-1}\int
 \sqrt{E_\rho[Z_+^2\mid\mathcal C_0]E_\rho[Z_-^2\mid\mathcal C_0]}\,d\rho
 \le a .
 \end{aligned}                                                     \tag{DPE23}
\]
分母 \(m\) 在两次条件 Cauchy 后恰好消去。

## 4　沿真实辅助时间的加权比值

这里仅使用 DPE21 和扩散乘积法则。下标表示辅助时间，\(g_t=g(\omega_t,y)\)。对任意实数 \(D_*\ge1\)，令 \(\alpha=1/D_*\)，
\[
 u_t=g^\alpha P_t g^{-\alpha},\quad
 M(t,p)=\int g u_t^p\,dQ,\quad
 H(t,p)=p^{-1}\log M(t,p),\qquad p>1 .
                                                                  \tag{DPE24}
\]
有限原格上 \(g\) 光滑正且有正下界。DPE14 中的桥卷积只在闭内区间，导数在每张固定原格可积。这里 \(P_t\) 在每个 \(y\) 上作用同一个整圆半群。置 \(X=\nabla\log u_t,\ Y=\nabla\log g\)。分部给
\[
 \begin{aligned}
 -M_t/p
 &=\int \Gamma(g^{1+\alpha}u_t^{p-1},g^{-\alpha}u_t)\,dQ\\
 &=\beta^{-1}\!\int g u_t^p
   [(p-1)|X|^2+(1+2\alpha-p\alpha)X\cdot Y-\alpha(1+\alpha)|Y|^2]\,dQ,\\
 M_t&\le\frac{p(1+p\alpha)^2}{4(p-1)}
                   \int g u_t^p\Gamma(\log g)\,dQ .
 \end{aligned}                                                     \tag{DPE25}
\]
次行的交叉系数必须保留。配方用
\((1+2\alpha-p\alpha)^2+4(p-1)\alpha(1+\alpha)=(1+p\alpha)^2\)。
在概率底 \(g u_t^p dQ/M\) 上用对数 Jensen 和 DPE21，
\[
 \kappa\int g u_t^p\Gamma(\log g)dQ\le p M_p-M\log M,\qquad
 H_t\le\frac{p^2(1+p\alpha)^2}{4\kappa(p-1)}H_p .
                                                                  \tag{DPE26}
\]
按右端系数的负值选 \(dp/dt\)，沿此曲线 \(H\) 非增。初值为 \(\log\int g\,dQ/p\le0\)。从任意大有限 \(p\) 降到一可覆盖的开时间段的上端为
\[
 s_*(D_*,b)=4\kappa\int_1^\infty
               \frac{p-1}{p^2(1+p/D_*)^2}\,dp
 =\frac{b^2}{32}\left[(1+2/D_*)\log(1+D_*)-2\right].
                                                                  \tag{DPE27}
\]
原函数为 \(1/p+(D_*+1)/(D_*+p)+(1+2/D_*)\log(p/(D_*+p))\)。先在内点把末幂降到一，后对时间用连续性。积分 \(u_s\) 得到真实平稳路径界
\[
       E_Q\,g_0^{\,1+1/D_*}g_s^{-1/D_*}\le1
            \qquad(0\le s\le s_*(D_*,b)).
                                                                  \tag{DPE28}
\]
该步没有按时间分段重抽条件带。\(D_*=1\) 已覆盖 \(s=b^2/512\)，因为 \(\log2\ge2(1/3+1/81)=56/81>11/16\)。随 \(D_*\) 增大，\(s_*/b^2\) 无界。

## 5　消去辅助片，给出真实滞后逆幂

下面只在 \(Q\) 的平稳路径上积分。简写 \(w=w_k(U,y),\ w'=w_0(V,y)\)，\(h\) 为启动密度。设
\[
 n=9D_*+11,\qquad \sigma=(9D_*+16)/2 .
                                                                  \tag{DPE29}
\]
DPE12、22、28、23 给以下四项的积分上端。表中第三列除以 \(2n\) 是 Hölder 的权。
\[
 \begin{array}{c|c|c}
 \text{项}&\text{积分上端}&\text{分子}\\ \hline
 h^{6/5}w^{-1/5}&a&5\\
 h^{6/5}g_0^{-1/5}&a^{3/5}&15(D_*+1)\\
 g_0^{1+1/D_*}g_s^{-1/D_*}&1&3D_*\\
 g_s^{3/2}(w')^{-1/2}&a&2
 \end{array}
                                                                  \tag{DPE30}
\]
最后一项只用 \(Q\) 的平稳性。加权乘积恰为 \(h(h/\sqrt{ww'})^{1/n}\)。给定整条原路径，\(h\,d\pi(y)\) 是概率，\(\sqrt{ww'}/h\) 在此概率下的均值为 \(A_k(U,V)\)。负幂 Jensen 后得到核心估计
\[
 \boxed{\quad E_{\mathcal P} A_k(X_k(\omega_0),X_0(\omega_s))^{-1/n}
      \ \le\ a^{\sigma/n}\ \le\ r^{\sigma/n},
 \quad |k|\le b\le N/4,\quad 0\le s\le s_*(D_*,b).\quad}
                                                                  \tag{DPE31}
\]
\(E_{\mathcal P}\) 包含真实辅助路径。积分走完后无 \(y\)，也无两独立补圆。DPE31 是任意有限 Wilson 格上的估计。由 DPE4 及密度换底，对任意 \(z>0\)，
\[
 \begin{aligned}
 \Pr\{-\log A_k>\sigma\log r+z\}&\le e^{-z/n},\\
 \Pr\{\imath_s^{(k)}<L-\sigma\log r-2z\}&\le e^{-z/n}+e^{-z},\\
 I(U:V)&\ge L+E\log A_k\ge L-\sigma\log r .
 \end{aligned}                                                     \tag{DPE32}
\]
末行在真联合下用 \(\log\) 的 Jensen 于 \(A_k e^{-\imath_s^{(k)}}\)，再用 DPE31。不需要把静态核 \(A_k\) 当作实际转移密度。第二、三行取 \(s>0\)。

可以用独立先验重新计算读数，无须估计首根。定义
\[
 \tau=\int A^2\,d\pi^2=\frac{K_{2N}}{K^2},\qquad
                  (KR^2)^{-1}\le\tau\le K^{-1}.
                                                                  \tag{DPE33}
\]
下端是 \(N/2,N,2N\) 上对数凸性。用未归零整圈和双圈配分之比也给同一数，共同减法消去。对任何单片报告 \(U,V\)，
\[
 \mathcal S_s^{(k)}=A_k(U,V)/\tau,\qquad
 \Pr\{\mathcal S_s^{(k)}<e^{L-\sigma\log r-z}\}\le e^{-z/n},
                      \qquad \mathcal S_s^{(k)}\le K R^2 .
                                                                  \tag{DPE34}
\]
这项上端甚至在两个读数任意耦合时都成立。DPE31 的第一层费用 \(a\) 也能直接量出，它是同一原圆上 \(B\) 的静态均值，\(B\) 恰为用 \(N-2b\) 步核归一化后两带端亲和度的倒数。

## 6　普通正峰与热秩无界分开检验

### 6.1　一般正峰，单条平稳路径即可

取 \(N\ge4096,\ b=\lfloor N/1024\rfloor,\ D_*=1\)，用 \(b\ge3N/4096\) 得
\[
 0<s\le 2^{-30} N^2\le b^2/512,\qquad
 n=20,\quad \sigma=25/2,\qquad \log r\le(\log R)/256 .
                                                                  \tag{DPE35}
\]
当 \(R\le K^{10}\)，有 \(\sigma\log r\le125L/256\)。在 DPE5 上，对任一预定 \(|k|\le b\)，
\[
 \begin{aligned}
 \Pr\{ A_k<K^{-5/8}\}&\le K^{-7/1024},\\
 \Pr\{\imath_s^{(k)}<L/4\}&\le K^{-7/1024}+K^{-1/8},
 \qquad I(U:V)\ge (131/256)L .
 \end{aligned}                                                     \tag{DPE36}
\]
首行用 \(5/8-125/256=35/256\)，次行对好事件直接换底。自由场用的较宽条件 \(R\le K^{18}\) 若也有 DPE31，同样得到
\[
 \Pr\{A_k<K^{-15/16}\}\le K^{-3/1024},\qquad
 \Pr\{\imath_s^{(k)}<L/32\}\le K^{-3/1024}+K^{-1/32}.
                                                                  \tag{DPE37}
\]
这里 \(15/16-225/256=15/256\)。DPE36 包括 PA52 的 \(s=2\cdot2^{-64}N^2\)，证明针对实际两片的真律，未从 PA58 的算子序推断逐元序。新读数并不回答同一滞后下物理位置恰隔 \(N/2\) 的两片。

对任一 DPE35 菜单，DPE34、36 和 DPE6 得到无须求辅助热核的有界判据
\[
 \boxed{\quad
 \limsup_{T\to\infty}\limsup_{m\to\infty}\limsup_{\rm orig}
     \Pr\{\mathcal S_s^{(k)}\ge T\}
 =\begin{cases}
      0,&b_m\to0,\\
      1,&\limsup_m b_m>0 .
   \end{cases}\quad}
                                                                  \tag{DPE38}
\]
最外与最内的上极限各可换成下极限。无峰时在每个固定 \(T\) 上其实有 \(A_k\to1\) 于概率，因为 DPE31、6 使 \(E A_k^{-1/n}\to1\)。这点还适用于任意固定 \(s/N^2\)，只须选充分大而固定的 \(D_*\)。再由 DPE33 得 \(\mathcal S_s^{(k)}\to k_*\) 于概率。没有从这里推出无峰时实际 \(\imath_s^{(k)}\) 有同一上端。

### 6.2　两条路径，四份原开配分

现在取 \(k=0\)。独立启动两次 DPE2，报告 \((U_i,V_i)\)，设 \(A_{ij}=A(U_i,V_j)\)。在两次的**未归零整圈开配分**上取
\[
 \epsilon_s=\Pr\{W_N(U_1,V_1)W_N(U_2,V_2)
                 \le 2W_N(U_1,V_2)W_N(U_2,V_1)\}
            =\Pr\{A_{11}A_{22}\le2 A_{12}A_{21}\}.
                                                                  \tag{DPE39}
\]
同侧因子相消，阈值固定为二。DAP104 用的是半圈，且试验律不同。由 DPE4、36，同根取下端 \(K^{-5/8}\)，错配取上端 \(K^{-3/4}\)，当 \(K>16\) 时
\[
         \epsilon_s\le2K^{-7/1024}+2K^{-1/4}
                \quad\text{在 DPE35 且 }R\le K^{10}.
                                                                  \tag{DPE40}
\]
无峰的反向更精确。原谱取实正交基，令
\[
 W_i=-N\log z_i,\quad p_i=z_i^N/K,\quad
 f_i=\sqrt K\,\phi_i/d_N,\quad F(x)=(\sqrt{p_i} f_i(x))_i .
 \qquad \|F(x)\|=1,\quad A(x,x')=\langle F(x),F(x')\rangle .
                                                                  \tag{DPE41}
\]
同根有 \(\|F(U_i)-F(V_i)\|\to0\) 于概率。错配两项因此都与 \(A(U_1,U_2)\) 相差 \(o_P(1)\)。DPE4、33 给这个独立读数的均值和二阶矩都趋 \(1/k_*\)。它在 \([0,1]\)，故其分布趋向在一处质量 \(1/k_*\)、在零处质量 \(1-1/k_*\) 的二点分布。两种极限都不落在 DPE39 的等号上。于是
\[
 \boxed{\quad
 \lim_{T\to\infty}\liminf_{m\to\infty}\liminf_{\rm orig}\epsilon_s
 =\begin{cases}
     1/k_*,& b_m\to0,\\
     0,&\limsup_m b_m>0 .
  \end{cases}\quad}
                                                                  \tag{DPE42}
\]
最内下极限也可改上极限。任意大于一的固定比较因子均可用，正峰支只要相应提高 \(K\) 的下限。无峰支在任意固定 \(s/N^2\) 仍有相同极限。

### 6.3　任意固定正时长，检验无界热秩

单取 \(T=1,\ k=0,\ b=N/8\)，固定任意 \(c>0\) 令 \(s=cN^2\)。取足够大而固定的 \(D_*\) 使 DPE27 适用。按 [#107 (3)](../../2026-12-14/physical-mark107/README.md)、[FN1](../physical-front164/README.md) 在这个固定盒上 \(Z_m(1,4)=h_m+O(1),\ h_m=X_m+O(1)\)，此处 \(X_m\) 指标准空间 \((4,8,32)\) 的普通热秩。换轴后仍减去新空间的首根 \(4 A_m(1)\)，后者有界。故每个固定盒原限后
\[
             K\asymp 1+X_m,\qquad R\le C .
                                                                  \tag{DPE43}
\]
在 \(X_m\to\infty\) 的任一子列上，DPE32 使任意 \(\delta>0\) 满足
\[
  \Pr\{\imath_s^{(0)}<(1-\delta)L\}\longrightarrow0,\qquad
  \epsilon_s\longrightarrow0.
                                                                  \tag{DPE44}
\]
次式可取同根 \(K^{-1/4}\)、异根 \(K^{-1/2}\)。若要冷却更久，可随格取 \(D_*=\sqrt{1+L}\)。此时 \(n,\sigma=O(\sqrt{1+L})\)，DPE27 允许 \(s/N^2\) 增至 \(\log(1+L)/8192\) 于充分大 \(L\)。DPE44 仍成立。任取 \(D_*\to\infty,\ D_*=o(L)\) 也可在相应时段使用。

反向只需有界 \(K,R\)。给 \(K,R\le C\) 与固定时长上端，取固定 \(D_*\)。由 DPE31 可选常数 \(0<\eta<1\) 使同根 \(A_{ii}\ge\eta\) 的概率至少 \(3/4\)。保留 \(W_i\le B_0\) 的全部坐标，投影记为 \(F_{\le B_0}\)。有
\[
 \#\{i:W_i\le B_0\}\le K R e^{B_0/2},\qquad
 E_\pi\|F-F_{\le B_0}\|^2
       =\sum_{W_i>B_0}p_i\le R e^{-B_0/2}.
                                                                  \tag{DPE45}
\]
取有限 \(B_0\) 使向量尾大于 \(\eta/32\) 的概率至多 \(1/4\)。在同根达标且 \(U_i\) 的尾合格的事件上，将 \(F_{\le B_0}(U_i)\) 按直径 \(\eta/8\) 以内的网格分成至多 \(J=J(C,\eta)\) 格。两次独立实验均合格且同格的概率至少 \(1/(4J)\)。此时 \(\|F(U_1)-F(U_2)\|\le3\eta/16\)，两个错配各至少为相应同列原值的 \(13/16\)。因 \(2(13/16)^2>1\)，DPE39 必败。因此对任意固定 \(c>0\)，
\[
 \boxed{\quad \liminf_m\liminf_{\rm orig}\epsilon_{cN^2}=0
             \quad\Longleftrightarrow\quad \limsup_m X_m=\infty
       \qquad(T=1).\quad}
                                                                  \tag{DPE46}
\]
最内也可取上极限。右向只需时长有固定上端。若换成 DPE44 的自适应时长，热秩有界仍保证所取时长有界。这项零判据只检出无界热秩。正下限可以排除该支，无法排除有界热秩的普通正峰。

## 7　真实物理片列与整圆辅助低谱的交叠

### 7.1　同时压两头

仍取 \(k=0\)。令 \(E\) 为任意片轨道集，\(p=\pi(E)\)，可随格选。取 \(J f(\omega)=f(X_0(\omega))\)，\(L^2(\mathcal P)\) 的点规不变空间中 \(G\) 的实正交基为 \(\psi_j\)，本征值为 \(\lambda_j\)。由于 \(J^*P_sJ\) 是正半定 Markov 算子，两个时刻都落在 \(E\) 的概率至少为 \(p^2\)。按事件条件化用负幂 Jensen 得
\[
 \begin{aligned}
 M_E(s)&=E_{\mathcal P}[1_E(U)1_E(V) A(U,V)]\\
 &\ge p^{2(n+1)} r^{-\sigma},\\
 M_E(s)&=\sum_{i,j}p_i e^{-s\lambda_j}
       |\langle J(1_E f_i),\psi_j\rangle|^2 .
 \end{aligned}                                                     \tag{DPE47}
\]
两项片选择相同。末行用 DPE41 和谱分解，逐点的核级数绝对和至多一，所有热权均保留。此处没有跨原限交换无限维迹。

令 \(C_E(B,\Lambda)\) 为重叠阵，仅取 \(W_i\le B,\ N^2\lambda_j\le\Lambda\)，实元为 \(\langle J(1_E f_i),\psi_j\rangle\)。其算子范数至多一。对 \(0<\zeta\le1\)，记 \(q_E(B,\Lambda,\zeta)\) 为奇异值平方至少 \(\zeta\) 的个数。DPE45、47 给
\[
 \begin{aligned}
 K^{-1}\|C_E(B,\Lambda)\|_{\rm HS}^2
      &\ge p^{2(n+1)}r^{-\sigma}-R e^{-B/2}-e^{-s\Lambda/N^2},\\
 K^{-1}q_E(B,\Lambda,\zeta)
      &\ge p^{2(n+1)}r^{-\sigma}
                 -R e^{-B/2}-e^{-s\Lambda/N^2}-\zeta R e^{B/2}.
 \end{aligned}                                                     \tag{DPE48}
\]
确实每个 \(p_i\le1/K\)，高物理能量行的总贡献至多尾质量，高辅助能量列的总贡献至多给定的指数。小奇异值的平方和至多行数乘 \(\zeta\)。两侧若再各删 \(r_1,r_2\) 维任意方向，该计数至多损失 \(r_1+r_2\)，由极小极大式可见。

固定 \(s=2^{-30}N^2\)。在 DPE5 上用 DPE35，令 \(C_R\) 为 \(\log R\le C_R T\) 的共同上界。任给 \(p\ge p_0>0\)，取固定足够大 \(C\) 使 \(C/2-C_R>(125/256) C_R+1,\ 2^{-30}C>(125/256)C_R+1\)，则在充分大固定 \(T\) 后
\[
 q_E(CT,CT,e^{-CT})\ge
       \tfrac12 p_0^{42} K r^{-25/2}
         \ge\tfrac12 p_0^{42} K^{131/256}.
                                                                  \tag{DPE49}
\]
第一步用 \(\log r\le C_R T/256\)，故尾扣费不需要 \(\log K=O(T)\)。这一点在热秩平台极高时仍成立。若只要无界热秩支，DPE43 的 \(T=1\) 上，任意固定 \(s/N^2>0\) 都可取足够大而固定的 \(B,\Lambda\) 与固定小 \(\zeta>0\)，得 \(q_E\ge c K\)。在这支中辅助能量只到常数乘 \(N^{-2}\)。

### 7.2　低谱的反向量词

无峰支对每个固定 \(B\) 有
\[
 \#\{W_i\le B\}\le K+(1+e^{B/2})K(R-1).
                                                                  \tag{DPE50}
\]
逐个用 \(1-e^{-W}\le(1+e^{B/2})(e^{-W/2}-e^{-W})\) 于 \(0\le W\le B\) 即可。故 DPE6 在固定 \(B=CT\) 下给计数上极限至多 \(k_*\)。先增 \(T\) 再放物理层会破坏这一论证。于是对任一满足 \(p\ge p_0>0\) 的菜单，
\[
 \boxed{\quad b_m\to0\quad\Longleftrightarrow\quad
 \forall C>0,\quad
 \liminf_{T\to\infty}\limsup_m\liminf_{\rm orig}
 \frac{\log(1+q_E(CT,CT,e^{-CT}))}{T}=0 .\quad}
                                                                  \tag{DPE51}
\]
可以只查趋于无穷的正整数 \(C\)，也可以把 \(q_E\) 换为相同阵的 HS 平方。只要有任一正质量片集可在所有子列实现这样的上端，就能排除一般正峰。更强的充分条件是对每个固定大 \(C\)，仅用辅助点规不变根数 \(\#\{\lambda_j\le CT/N^2\}\) 即有相同的次指数上端。后者不主张必要性。

### 7.3　不用辅助谱的有限列读数

令 \(A_B(x,x')=\langle F_{\le B}(x),F_{\le B}(x')\rangle\)，它可能变号。由两端真实边缘都是 \(\pi\) 及 Cauchy，
\[
       E|A-A_B|\le R e^{-B/2}
                                                                  \tag{DPE52}
\]
对真滞后和独立读数都成立。选择 \(z>0,\ H=\sigma\log r+z,\ B=2(\log R+H+z)\)。用阈值 \(\frac12 e^{-H}\) 时
\[
 \Pr_{\rm lag}\{A_B<e^{-H}/2\}\le e^{-z/n}+2e^{-z},\qquad
 \Pr_{\pi^2}\{A_B\ge e^{-H}/2\}\le 4e^H/K+4e^{-z}.
                                                                  \tag{DPE53}
\]
首式以 \(A\ge e^{-H}\) 为好事件，次式先把 \(A\ge e^{-H}/4\) 单列。这次两端只需报同一谱基的有限实向量。DPE5、35 上取 \(z=\gamma T/8\)，有 \(H\le (157/256)L,\ B\le C T\)，两错率指数小。也可将有界判据改为
\[
 \limsup_{T\to\infty}\limsup_m\limsup_{\rm orig}
    \Pr\{A_{CT}(U,V)/\tau\ge T\}.
                                                                  \tag{DPE54}
\]
无峰时由 \(|A_{CT}|\le1\) 及 DPE33 对所有 \(C\) 给零。正峰时对任意足够大的固定 \(C\)，沿同列 DPE52–53 给一。报告维数按 DPE45 为至多 \(K R e^{CT/2}\)，在每一固定物理前缀的原限内有界，随热秩可能很大。DPE49 也表明不能把所有谱方向压到任意小秩而保留这份重叠。未给一般非线性编码的维数下限。

## 8　原圆的物理对径也能直接读，代价改为较短热迹

DPE31 把终点放在比较带的正中。在无界热秩支可让启动片走到物理对径，仍只用 \(A\) 和同一条原圆路径。这里没有把 DPE36 的一般正峰结论沿用到对径。

### 8.1　以两读片的中点为带心

取 \([-b,b]\) 真带，放宽到 \(b<N/2\)，选 \(0\le j<b,\ h_*=b-j\)。启动只读 \(X_j(\omega_0)\)，终点只读 \(X_{-j}(\omega_s)\)。DPE7–12 仍成立，保留 \(a\le r=K_{N-2b}/K\)，当 \(b>N/4\) 时不使用 DPE8 中最后的 \(R\) 幂界。另记
\[
 \mathcal C=(X_{-j},y),\quad m_\pm=E_\rho[Z_\pm\mid\mathcal C],\qquad
      \int m_+m_-\,d\rho=K,\qquad
      \int m_\pm^2d\rho\le K a .
                                                                  \tag{DPE55}
\]
第一等式由条件独立与 \(\int h\,dQ=1\)。从终读位置 \(-j\) 起向两侧读，臂长分别为 \(b+j,b-j\)。每臂各用自己的长度构造 DPE15、16。DPE18 右端各用 \(m_\pm\)。两臂的梯度在 DPE20 里各保留自己的长度分母，故
\[
                  \int g e^{(h_*^2/128)\Gamma(\log g)}\,dQ\le1.
                                                                  \tag{DPE56}
\]
DPE23 也成立，对象为 \(w_{-j}\)，分母 \(m\) 改成 \(\sqrt{m_+m_-}\)。DPE22 的 \(E_P(m_\pm/F_\pm)\le1\) 不动，另两项只能直接套 DPE12 的半次幂。于是
\[
 \int h^{8/7}g^{-1/7}dQ\le a^{5/7},\qquad
 \int g^{3/2}w_{-j}(X_{-j},y)^{-1/2}\,dQ\le a .
                                                                  \tag{DPE57}
\]
首项的五个因子仍按 DPE22 排列，权改为 \((1,2,2,1,1)/7\)。DPE30 现在以 \(w_j,w_{-j}\) 在两端收费，四个权的分子改为 \(5,21(D_*+1),3D_*,2\)，分母为 \(24D_*+28\)。两张片对应的静态核相同。按相反顺序配两段弧再用一次 Cauchy，
\[
 \begin{aligned}
 A^{[j]}(x,x')&=\int\sqrt{w_j(x,y)w_j(x',y)}\,d\pi(y)\\
 &\le \frac{\sqrt{\bigl(\int S^{N/2-j}(x,y)S^{N/2+j}(x',y)\,dy\bigr)
                      \bigl(\int S^{N/2+j}(x,y)S^{N/2-j}(x',y)\,dy\bigr)}}
                 {d_N(x)d_N(x')}=A(x,x').
 \end{aligned}                                                     \tag{DPE58}
\]
因此终读片和启动片**直接用同一个整圈开配分**就够。记 \(n'=12D_*+14,\ \sigma'=(15D_*+22)/2\)，得
\[
 \boxed{\quad
 E_{\mathcal P} A(X_j(\omega_0),X_{-j}(\omega_s))^{-1/n'}
     \le r^{\sigma'/n'},\qquad 0\le s\le s_*(D_*,h_*).
 \quad}
                                                                  \tag{DPE59}
\]
这是同一只未切圆上的两张真片。若从中心抽另一只原圆后取它的对径值，或把辅助 \(y\) 说成原场中已经存在的对径值，均不能得到这里的路径换底。

### 8.2　物理对径及任意给定位置

取 \(b=3N/8,\ j=N/4\)，辅助时长任意固定 \(s=cN^2,\ c\ge0\)。DPE59 收的是
\[
      h_*=N/8,\qquad r=K_{N/4}/K,\qquad
            \limsup_{\rm orig}\log r\le C_T
              \quad\text{于每个固定 }T .
                                                                  \tag{DPE60}
\]
末项用 #107 (3) 在同一盒热时一与四的 \(h_m+O_T(1)\) 及各自的归零因子。沿 \(T=1\) 的无界热秩子列，DPE44 和 DPE46 对实际对径 \(X_0(\omega_0),X_{N/2}(\omega_s)\) 原样成立。DPE46 反向用 DPE59 给同根 \(A\) 的下分位，DPE45 及网格论证不变。增时长到 DPE44 的 \(\log(1+L)/8192\) 仍成立。DPE6 的无峰支在 DPE60 上由 L1 有 \(r\to1\)，故 DPE42 的无峰端也成立。

所有偶数格距 \(2j\le N/2\) 在同一时段有相同上端。若是奇数格距，把一端移一格再用 [DDR51](../physical-drift198/README.md)，
\[
 E|A(X_i(\omega_0),V)-A(X_{i+1}(\omega_0),V)|^2
                 \le 12(K_{N-1}/K-1)\longrightarrow0
                    \qquad\text{于每个固定原限}.
                                                                  \tag{DPE61}
\]
这里的 \(V\) 可为任一实际终片。DPE44、46 只需正下分位或有严格余量的阈值，固定前缀的 \(K\) 原限有限，故奇数格距下这些物理结论也成立。未把 DPE61 当成有限格负幂的替代。

**在有界热秩正峰上能说多少。** DPE59 在物理对径给 \(I\ge L-\sigma'\log(K_{N/4}/K)\)。若另有一条 DPE5 子列在所选 \(D_*\) 满足 \(\sigma'\log(K_{N/4}/K)\le(1-\delta)L\) 且 \(\delta>0\) 固定，也能以指数精度检出这条子列。未从 DPE5 得到这个新比值。因而在任意固定时长、对径这一路，只给无界热秩支的无条件必要量与上述带条件的正峰检验。

## 9　反查与边界

### 9.1　固定比较余量不能随意去掉

取 \(M\) 态，\(P_0\) 为均匀常数投影，\(S=P_0+\lambda(1-P_0)\)，取 \(0<\lambda^N=M^{-4}<1\)。整步核严格正，\(K,R\to1\)，\(A\) 的对角为一，非对角均为
\[
        \frac{1-\lambda^N}{1+(M-1)\lambda^N}\longrightarrow1.
                                                                  \tag{DPE62}
\]
若辅助读数原地不变，则把 DPE39 比较因子从二降到一，含平手的失率只有 \(1/M\)，错误地趋零。即使以概率趋零的可逆重抽代替原地不变，结论相同。因子为二时失率趋一。这个反例只反查由有限正核和近平台推出的比较，未给它附加 Wilson 局部漂移。

### 9.2　三色自由 Maxwell 的真滞后

按 [DAP49–56](../physical-aperture199/README.md)、[H §11](../physical-hodge136/README.md) 的自由对照，非零横模在实正交坐标中作整圆平稳单位扩散。零模保留实提升、绕数、紧平坦角和磁通量，辅助时间中不更新离散标记。取各向长 \(l_i=(T,8,32)_i\)，\(n_i=Nl_i/4\)，最小绝对值整数波数 \(k_i\)。写
\[
 \omega=2\operatorname{arsinh}
      \sqrt{\sum_i\sin^2(\pi k_i/n_i)},\quad
 d_j^{\rm osc}=4\sinh^2(\omega/2)+4\sin^2(\pi j/N),\quad
 Q_*=8\pi\sqrt{\sum_i(k_i/l_i)^2}.
                                                                  \tag{DPE63}
\]
先固定 \(T\) 和非零波数，辅助时间 \(s=cN^2,\ c>0\)。时间 Fourier 对角化给同一片的两时刻相关
\[
 \rho_{N,c}=
 \frac{\sum_{j\bmod N}e^{-cN^2 d_j^{\rm osc}}/d_j^{\rm osc}}
      {\sum_{j\bmod N}1/d_j^{\rm osc}}
 \quad\longrightarrow\quad
 \rho_c(Q_*)=
 \frac{\sum_{j\in\mathbb Z}e^{-c(Q_*^2+4\pi^2j^2)}/(Q_*^2+4\pi^2j^2)}
      {\sum_{j\in\mathbb Z}1/(Q_*^2+4\pi^2j^2)} .
                                                                  \tag{DPE64}
\]
取最小时间波数代表，支配由正弦弦线给出。物理对径再在分子的时间频率上乘 \((-1)^j\)。其连续极限分子也严格正，可将 \(e^{-c d}/d\) 写成从 \(c\) 至无穷的热积分，按周期高斯卷积在半圈的正值求和。对任一固定 \(c>0\)，在 \(k_2=0,k_3=1,|k_1|\le T/32\) 上，\(Q_*\) 落在离零的固定紧段。这两种相关都有严格正下端。全部非零模的绝对相关不超过 \(e^{-c Q_*^2}\) 于原限，原格也有同型上端，指数乘一固定正数。故同片及对径的振子信息均满足
\[
 6\sum_{\boldsymbol k\ne0} -\tfrac12\log(1-\rho^2)
                           =\Theta_c(T).
                                                                  \tag{DPE65}
\]
共轭对分两个实相位，自反频率只计一次。上端按负对数级数展开，纵向非零和在第 \(p\) 项至多 \(C_c T/\sqrt p\)，两个横向和各有固定上端，纵向为零的余项指数可和。固定耦合的磁与时间绕数熵合计 \(O(1+\log T)\)，直接用九个方向各自的整数高斯和与二阶矩。紧角的共同实提升零频在辅助时间给片值独立加方差 \(2cN/\beta\) 的绕圈噪声。各角在片的正交归一坐标周期为 \(O(\sqrt{NT}/l_i)\)，由绕圈高斯相对均匀底的上端 \(1+C_c\sqrt T/l_i\) 得附加信息至多 \(O_c(1+\log T)\)。这也可先给全部离散标记，再把零频以外的角波动当作任意随机平移。故自由同片信息不会在固定物理辅助时长有普遍的 \(o(T)\) 上端。

另核同片 \(A\)。令 \(\rho=\operatorname{sech}(N\omega/2)\)，单模片方差 \(C=\coth(N\omega/2)/(2\beta\sinh\omega)\)。高斯条件的亲和度与真滞后负幂为
\[
 A(x,x')=\exp\{-\rho^2(x-x')^2/[8 C(1-\rho^2)]\},\qquad
 E A^{-1/n}=
 \left(1-\frac{\rho^2(1-\rho_{N,c})}{2n(1-\rho^2)}\right)^{-1/2}
                                                                  \tag{DPE66}
\]
于括号为正时。这里 \(\rho\) 用物理对径，\(\rho_{N,c}\) 用辅助时间，二者不能互换。DPE65–66 为自由模型直接计算，未假设非紧高斯具有紧 Wilson 核的正下界。

### 9.3　另几种物理限序

* [紧致 \(U(1)\)](../../2026-12-14/physical-neutral106/CONTROLS.md) 在 \(\beta=B_0\log(1/a_{\rm lat}), B_0>8\) 的逐盒标定中，紧平坦角使热秩发散。保留磁分量和非零横模，设 \(v_j=\coth(\pi j/32)\)，一份或三份的三时比上端 \([4v_1v_3/(v_1+v_3)^2]^r<1,\ r=1,3\)。该支不具普通 S1。DPE65 的自由色不代表紧 Wilson 的相。
* [三色 Maxwell 的另一限序](../physical-hodge136/README.md) 先逐盒连续化，若沿 \((x,Y,Z)\) 取热长 \(\rho x\)，纵模 \(xE\to2\pi\)，同比方盒有 \(YE=2\pi\)，反动量对为 \(4\pi<32\)。固定 \(Y,Z\) 只增 \(x\) 时 \(YE\to0\) 且热秩有界。固定 \(Z\) 同增 \(Y=x\)，平坦通量因子渐近为 \([x/(\rho Z)]^3\)，三时比留 \(64/27\)。没有把它们挪入固定热长四的 DPE64。
* 等边共形若普通全热迹有正有限极限则 \(X_m\) 有界，两正热根 \(u,v\) 重数 \(a,b\) 在三迹差中给 \(abuv(u-v)^2\)。伴随 Banks–Zaks 的形式两圈零点不单独作相存在的证据，热边界超杨–米尔斯还需检查平坦方向及反周期换轴。未将物质行列式或超迹放进 DPE14。
* 固定三维 Ising 解禁闭临界宽 \(Z_c=1/T_c\) 时 \(Z_c/u_m\to0\)，若固定裸层数则宽度在原限内趋零。这两种取法均不在 DPE1 的放大序内。
* 紫外反查中，裸 \(O(1/\beta)\) 可压过 \(4\sin^2(\pi/L_{\rm lat})\)，转物理平方单位另有 \(a_{\rm lat}^{-2}\)。波数 \(\pi/2\) 的正余弦平方和为一，辅助根仍可为 \(8\sin^2(\pi/4)=4\)。[原 (29)、(54)–(60)](../physical-stride168/INPUT.md) 中同参双根、整色逐对保和、原号减交换号、共同 Gram、两片可见、正窗乘子与导数、逐面有序色括号及混合项须共同保留。DPE19 的点规消去只针对本核的一步桥，未导出该跨副本更新的乘子距离矩或实际失配。

## 10　无界热秩支上，片热列在极低辅助谱的权重

### 10.1　标准热圆及真片热列

本节把 \(T=1\) 的前两轴互换，周期为 \((1,4,8,32)\)，**本节和 §11.2 中 \(N\) 是长度一的格数**，取 \(8\mid N\)。更新仍是全边 DPE2。\(S,K,R,L,\pi,A,F,J\) 依 DPE1、3、41、47 按新轴重算。以下先沿热秩无界的一条发散列。令
\[
 X=K^2/K_{2N},\qquad \ell=\log X,\qquad
 c_X=\log(K/K_{2N}),\qquad
 Xp_i=e^{c_X-W_i},\qquad L=\ell-c_X .
                                                                  \tag{DPE67}
\]
由 [C2–4 及 §3 对真实平移动量的处理](../physical-label118/CIRCLE.md) 有 \(0\le c_X=O(1)\)。所有估计在各个固定物理层的相容原格上使用，常数可吸收前缀提取误差。

在 \(X_t,X_{t+N/4}\) 上读 [B11](../physical-bands140/README.md) 的对称两片号 \(D_t\)，单片号 \(D(x)\) 用 B14 的排列，\(q_j=\pi\{D=j\}\)。记 \(e_j=1_{\{D=j\}}/\sqrt{q_j}\in L^2(\pi)\)，零质量时置零。将 \(F\) 等距写成 DPE3 的整行 \(\sqrt{w_0(x,\cdot)}\in L^2(\pi)\)，因为该行沿 \(f_i\) 的实系数为 \(\sqrt{p_i}f_i(x)\)。这时有
\[
 \sup_t E_{\mathcal P}\|F(X_t)-e_{D_0}\|^2\le C\ell^{-4/3},
 \qquad
 \sup_{t,t'} E_{\mathcal P}\|F(X_t)-F(X_{t'})\|^2\le C\ell^{-4/3}.
                                                                  \tag{DPE68}
\]
为核第一式，在起点为 \(0,N/2\) 的两条四分之一闭带上直接用 B17，间距取四分之一。保留两起片，真实联合到
\(\sum_j\Pr(D_0=j)\mathcal L(X_0\mid D_0=j)^{\otimes2}\)
的 TV 至多 \(C/X\)。各带内将号改成 \(D(X_t)\) 的同圆错率至多 \(C\ell^{-4/3}\)。按联合 TV 先改号权、再逐个换条件边缘，费用至多该错率的五倍，即便有空行也成立。改后混合相对 \(\pi^2\) 的密度逐点平方根恰为 \(e_{D(x)}(y)\)。平方 Hellinger 距离至多二倍 TV，故 \(F(X_0)\) 与 \(e_{D(X_0)}\) 的均方差至多 \(C\ell^{-4/3}\)。再用 B14 和 B11 的两次换号即得。此处把单片的误差只付了一次常数倍，未把它降为两片号的 \(O(1/X)\)。

### 10.2　单片热列的截断谱矩

先列明旧三带估计在此处的适用性。按 [EX96–108](../physical-press169/TRIPLE.md)，令 \(I_j=1_{\{D_0=j\}}\)，有
\[
       \sum_j\langle I_j,\min(XN^2G,X/r_0) I_j\rangle
                    \le C/\log r_0\qquad(r_0\ge2).
                                                                  \tag{DPE69}
\]
原稿的工作盒是立方。本节直接在此矩形盒做同一证明，逐处要点如下。

* 以 \(N\) 代 EX 的时间格数。把 \(D_0\) 平移至中心在零的读法，另两中心取 \(N/3,2N/3\) 近邻整步，三处 \(N/8\) 半宽和切口范围 \([26N/192,28N/192]\) 仍互离正距。EX98 的归一热迹现在恰为 \(X\)。对 \(1/4\le v\le1/3\) 的实际段，\(e^{v c_X} S^{vN}\) 和其补段的核差 HS 平方由 [B1](../physical-bands140/README.md) 控在常数内，所有空隙算子范数有统一上界。EX99 正是 B11。
* EX100–103 的跨面桥、热方程和将每根边的贡献先作 Cauchy 都只需单位四元数路径积、时间分层与有界面度。EX104–106 的三处同号插入由本空间的真桥核给出，迹积只取两处 HS 范数、另一处算子范数，不乘任何空间边数。EX107 用距三中心的时间中点作确定权，邻面权差仍为 \(O(1/N)\)，没有改变硬号。
* 因此 EX108 的截断谱均值不等式在此仍成立。取 \(\varepsilon=r_0^{-1/8}/2,\ \tau_0=r_0^{-1/2}\)，括号为 \(O(r_0^{-3/8}+(\log r_0)^{-1/2}+r_0^{-1/16})\)，坏号项 \(O(r_0^{-3/8})\)，吸收平方根项得 DPE69。未在两盒间搬运任何辅助本征函数。

记 \(\Pi_t\) 为整场沿物理时间全平移的平均，\(B_*=X\ell N^2G\)。以下是真片热列的结论，
\[
 \boxed{\qquad
 \sum_i p_i\left[
   \langle J f_i,\min(B_*,\ell^{4/3})J f_i\rangle+
   \ell^{4/3}\|(1-\Pi_t)J f_i\|^2\right]\le C .
 \qquad}                                                         \tag{DPE70}
\]
取 \(r_0=X/\ell^{1/3}\)，则 \(\log r_0\ge\ell/2\) 于充分大的 \(X\)。DPE69 乘 \(\ell\) 得第一项对向量 \(\sum_j I_j e_j\) 的常数上端。以算子平方根作用 DPE68 的误差，平方至多 \(\ell^{4/3} C\ell^{-4/3}\)。第二项是时间平均的方差，直接用 DPE68。最后在 \(f_i\) 坐标上正交求和。DPE70 只含热核、原片提升和原全场生成元，试验不必知道任何标签。它没有把截断谱矩换成 \(J f_i\) 的无截断梯度。

### 10.3　离零的物理能窗和趋零的辅助能窗

取 \(0<\delta<1\)，在物理片上令
\[
 {\cal B}_\delta=\{i:\ |W_i-c_X|\le\delta,\ \mathbf m_i=0\},
 \qquad
 \bigl|\#{\cal B}_\delta-X\bigr|\le C(1+\delta^{-2}),\qquad
             Xp_i\ge e^{-\delta}\quad(i\in{\cal B}_\delta).
                                                                  \tag{DPE71}
\]
C3 给 \(W_i\le c_X+1\) 内的个数与 \(\sum(W_i-c_X)^2=O(1)\)。取全空间平移不变部分至多另删 \(O(1)\) 维，使用 C3 后的有限窗消混叠及标记接续。缩小能窗直接在这张格上用平方和，无须把移动端点当作极限谱的连续点。

令 \(P_d\) 为点规与四向全平移不变空间内 \(B_*\le d\) 的正交投影，\(1\le d\le\ell^{4/3}\)。这些投影交换，\(J f_i\) 在 DPE71 上已有点规和空间平移不变性。故 DPE70 的非负和给出
\[
 \begin{aligned}
  \sum_{i\in{\cal B}_\delta}\|(1-P_d)J f_i\|^2
       &\le C X/d,\\
  \#\{s_j^2(P_d J|_{{\cal B}_\delta})\ge 1-\eta\}
       &\ge X-C(1+\delta^{-2})-C X/(d\eta)\qquad(0<\eta<1).
 \end{aligned}                                                     \tag{DPE72}
\]
第二行在列空间用 \(1-J^*P_dJ\) 的迹，奇异值补零。只去掉辅助常数再扣一维。特别地，
\[
 \boxed{\begin{gathered}
 \delta=X^{-1/3},\quad d=\sqrt\ell,\quad \eta=\ell^{-1/4},\\
 |W_i-c_X|\le X^{-1/3},\quad
 0<N^2\lambda_j\le1/(X\sqrt\ell),\\
 \#\{s_j^2\ge1-\ell^{-1/4}\}\ \ge
               X-O(X^{2/3}+X\ell^{-1/4}).
 \end{gathered}}                                                  \tag{DPE73}
\]
在 DPE72 中也可对任一固定的小 \(\eta>0\) 取足够大但固定的 \(d\)，保留至少 \((1-\eta)X\) 个平方不小于 \(1-\eta\) 的方向。此时 \(N^2\lambda_j\) 只到 \(d/(X\log X)\)。

**何时能保证物理能量离零。** 任意无界序列的全历史必有无限多次整数纪录更新。按 [S5](../physical-spectra116/RECORDS.md)，在每次更新前固定层数的 \(j\)，有 \(X_j\) 距新纪录至多常数，\(a_j(4,8,32)\ge\eta_0/1024>0\)。由 C3 之前的 \(c_X=a_j(4,8,32)+O(1/X)\) 及前缀提取，可在这些层再取一列 \(c_X\to c_*>0\)。DPE73 的窗心因此能趋于严格正数。这里的能量在原限上是 \(W_i=u_j E_i\)，未声称未缩放的能量有正下端。若在所有这种正窗心列上证明 DPE73 的重叠只有 \((1-\eta_1)X\) 以下，\(\eta_1>0\) 固定，即可排除无界热秩。没有从这一项排除有界热秩正峰。

### 10.4　真滞后的信息和一批独立启动值

给任意两个位置 \(t,t'\)，用 \(U=X_t(\omega_0),\ V=X_{t'}(\omega_s)\)，记 \(a_s=E A(U,V),\ v=s/(X\ell N^2)\)。则
\[
 \boxed{\quad
       a_s\ge (1-C\ell^{-4/3})e^{-C v}-C\ell^{-4/3} .
       \quad}                                                     \tag{DPE74}
\]
若 \(t=t'\)，末项可去掉。在同位置上，按 DPE47 取 \(E\) 为全片，\(a_s\) 是谱变量 \(B_*\) 的 \(e^{-v B_*}\) 均值。DPE70 使 \(B_*>\ell^{4/3}\) 的质量为 \(O(\ell^{-4/3})\)，其余部分的条件一阶矩有界，在该部分用 Jensen。不同位置时，因 \(P_s\) 与平移交换并自伴，损失恰为
\(\langle F(X_t)-F(X_{t'}),P_s(F(X_t)-F(X_{t'}))\rangle/2\)，在静态空间对向量逐项配对。它非负且由 DPE68 控制。由此在 \(s=o(X\ell N^2)\) 内，\(A(U,V)\to1\) 于均方，含真实对径和任意奇距。

在 \(s>0,\ z>0\) 时，写 \(\imath\) 为这两个报告的实际对数密度。DPE4 的独立均值使
\[
     \Pr\{\imath\ge L-z\}\ge a_s-e^{-z},\qquad
     I(U:V)\ge L a_s-\log2 .
                                                                  \tag{DPE75}
\]
第一式在低密度事件积分 \(A\)，第二式用
\(e^{L A}\le1+(K-1)A\) 和相对熵的变分下端。特别在 \(s=cX\ell N^2\) 的任意固定 \(c>0\)，两式都保住正比例。对同位置，DPE74 还说明在 \(s=o(X\ell N^2\log\ell)\) 内，\(I(U:V)\ge\ell^{1-o(1)}\)。这项更长时段的下端没有给出趋一的识别概率。

再取 \(M\ge2\) 份独立的真启动，各份都按相同时间和位置读两次。只需第一份的终片。令
\[
 \begin{aligned}
 B_M(s)&=E\left(A(U_1,V_1)-2\max_{2\le h\le M} A(U_h,V_1)\right)_+,\\
 1&\ge B_M(s)\ge a_s-2(M-1)/K .
 \end{aligned}                                                     \tag{DPE76}
\]
下端用独立启动交叉时的 DPE4。上端只为说明读数有界。可只给第一份跑辅助时间，余下各份只起一次。每个比较只要原开配分及对角值。

热秩有界时有反向上端，且对 \(s\) **完全一致**。取 \(0<\theta<1,\ B>0,\ 0<\eta<1\)，按 DPE41 的 \(W_i\le B\) 取实列，维数为 \(D_B\)。令 \(K_\theta=\operatorname{Tr} S^{\theta N}\)，仅使用固定有理 \(\theta\) 与相容整步。则
\[
 \begin{split}
 D_B&\le K_\theta e^{\theta B},\\
 B_M(s)&\le \eta+2\sqrt{K_\theta/K}\, e^{-(1-\theta)B/2}
                    + (1+4/\eta)^{D_B}/M .
 \end{split}                                                       \tag{DPE77}
\]
把实列单位球用直径 \(\eta\) 的格覆盖，由半径 \(\eta/2\) 的极大分离集和体积比，格数至多 \((1+4/\eta)^{D_B}\)。按固定顺序分配边界。对 \(M\) 个启动，令各自的终片都作一次目标，把正部得分逐个平均，期望仍是 DPE76。每个非空格只豁免一个尾范数最小的启动。其余各自与本格豁免者比较，得分不超过两个整向量之差的范数，至多为 \(\eta\) 加本身尾范数的两倍。再用 DPE45 同法求尾的二阶矩即得。没有要求尾很小的概率在 \(M\) 次试验中同时成立。

取 \(s=cX\log(1+X)N^2\) 让有界热秩时也能定义，固定 \(c>0\)。在每一层用原格的 \(X\)，得
\[
 \boxed{\quad
 \lim_{M\to\infty}\limsup_m\liminf_{\rm orig}
 B_M(cX\log(1+X)N^2)>0
      \quad\Longleftrightarrow\quad \limsup_m X_m=\infty .
 \quad}                                                           \tag{DPE78}
\]
最内可改上极限。左端最外极限由单调性存在。正向反证时，若 \(X_m\) 有界，任意固定有理 \(\theta>0\) 的 \(K_\theta\) 在原限后由 #107 (3) 一致有界。故 DPE77 先增 \(M\)，再增 \(B\)、降 \(\eta\)，左侧只能为零。反向取发散列，在每个固定 \(M\) 用 DPE74、76 即可。沿这条发散列若 \(M=o(X)\) 也仍有正下端。

若要上端的收敛速度，任取固定 \(p>0\)，在 DPE77 取 \(B=(4p+4)\log\log M,\ \eta=(\log M)^{-p}\)，固定有理 \(0<\theta<1/(8p+8)\)。有界热秩时 \(D_B=O(\sqrt{\log M})\)，末项是 \(M^{-1+o(1)}\)，故对任意辅助时长都有
\[
        \limsup_m\limsup_{\rm orig}B_M(s)
                   =O_p\big((\log M)^{-p}\big).
                                                                  \tag{DPE79}
\]
这里下标 \(p\) 只表示常数可依赖 \(p\)。未在裸格趋细时使用趋零的物理热时。

### 10.5　一个静态检验样本

再用 DPE62 的正链，但改成 \(\lambda^N=e^{-a}\) 且 \(a>0\) 固定。令 \(M_0\) 表示状态数。此时 \(X=M_0+O_a(1),\ c_X=a+O_a(1/M_0)\)，\(M_0-1\) 个非首根都在 DPE73 的物理窗内。单片以状态本身作号，分量是均匀底上的归一坐标，逐个状态有
\[
  \|F(x)-e_x\|^2
    =2-2\frac{1+(M_0-1)e^{-a/2}}
                 {\sqrt{M_0[1+(M_0-1)e^{-a}]}}
    =O_a(M_0^{-1}).
                                                                  \tag{DPE80}
\]
若对同一启动的片状态人为取独立指数刷新率 \(1/(X\ell N^2)\)，则除常数外的谱变量 \(B_*\) 全为一，真均值为 \(e^{-v}+(1-e^{-v})/K\)。若改成每 \(N^2\) 一次刷新，则静态列完全相同，DPE70、74 的长时结论却失败。这里只比较两种片刷新，均未充当原四维全边更新。正核、原迹和单片识别本身没有确定该辅助时长。

## 11　把同一检验压到实用的二进制报告

### 11.1　共用随机方向，只报符号

这里只在 \(A\) 上工作。按 DPE52 的有限实列构造
\[
  h_B(x)=\|F_{>B}(x)\|
         =\sqrt{1-\|F_{\le B}(x)\|^2},\quad
  V_B(x)=(F_{\le B}(x),h_B(x)),\quad
  \bar A(x,y)=\langle V_B(x),V_B(y)\rangle .
                                                                  \tag{DPE81}
\]
每张片只需能量不超过 \(B\) 的列和归一因子。末坐标填成正的，故
\[
          0\le\bar A-A\le 2h_B(x)h_B(y),\qquad
          E(\bar A-A)\le2 R e^{-B/2}
                                                                  \tag{DPE82}
\]
对两张边缘为 \(\pi\) 的任何耦合都成立。

预先取 \(d\) 个独立实标准高斯方向 \(\xi_j\)，同一批全部片共用。报
\[
  b_j(x)=\operatorname{sgn}\langle\xi_j,V_B(x)\rangle,\qquad
  C_d(x,y)=d^{-1}\sum_{j=1}^d b_j(x)b_j(y),\qquad
  E_\xi C_d(x,y)=\Phi(\bar A(x,y)),\quad
             \Phi(u)=2\arcsin(u)/\pi .
                                                                  \tag{DPE83}
\]
在符号公式里的 \(\pi\) 表圆周率。固定片值后按两向量张成的平面算异号扇形即可，退化情形由连续性。凸性与零点切线给 \(u/2\le\Phi(u)\le u\) 于 \([0,1]\)。每个固定方向表的打分核秩至多 \(d\)。取符号、阈值和选最大者均为非线性，未宣称所有后续读数秩也不超过 \(d\)。下文概率及期望包含这份预先独立的公共随机数。

对一批 \(M\) 个比较，哪怕共用同一终片，给定全部片后有
\[
 \begin{aligned}
 \Pr_\xi\{|C_d-\Phi(\bar A)|\ge u\}&\le2 e^{-du^2/2}\quad(u>0),\\
 E_\xi\max_{i\le M}|C_{d,i}-\Phi(\bar A_i)|
      &\le\sqrt{2\log(2M)/d}.
 \end{aligned}                                                     \tag{DPE84}
\]
对一个符号积，中心化对数母函数的二阶导数是倾斜后的方差，至多一。对独立方向求和并除以 \(d\)，故对数母函数至多 \(t^2/(2d)\)。首行用两尾，次行将全部 \(2M\) 个有符号误差的指数求和，再用对数 Jensen 并选 \(t=\sqrt{2d\log(2M)}\)。不要求不同片对独立。

### 11.2　无界热秩，报告长度的阶能定准

用 DPE76 的 \(M\) 份启动，令
\[
 \begin{aligned}
 {\cal D}_{M,d}(s)
    &=E\left(C_d(U_1,V_1)-2\max(0,C_d(U_2,V_1),\ldots,C_d(U_M,V_1))\right)_+,\\
 {\cal D}_{M,d}(s)
    &\ge \tfrac12 a_s-2(M-1)(K^{-1}+2R e^{-B/2})
                         -3\sqrt{2\log(2M)/d}.
 \end{aligned}                                                     \tag{DPE85}
\]
下端先以 DPE84 把每个打分换成条件均值，再用 DPE82–83，对竞争者只用独立均值。上端只需给定片以后，先挑出 \(A(U_i,V_1)\) 最大的一名竞争者。该选择与随机方向无关，两项各按标准差付 \(1/\sqrt d\)。由 \(2\Phi(u)\ge u\) 及 \(\Phi(u)\le u\)，理想得分不超过 \((A_{11}-\max_{i\ge2} A_{i1})_++2h_B(U_1)h_B(V_1)\)。DPE77 的覆盖证明在比较系数为一时照用，故
\[
 {\cal D}_{M,d}(s)\le
 \eta+2\sqrt{K_\theta/K}\,e^{-(1-\theta)B_0/2}
     +\frac{(1+4/\eta)^{D_{B_0}}}{M}
     +2R e^{-B/2}+\frac3{\sqrt d}.
                                                                  \tag{DPE86}
\]
\(B_0\) 是覆盖时的能窗，和实际报告用的 \(B\) 分开。

固定 \(c>0,\ s=cX\log(1+X)N^2\)，取 \(B=4\log M,\ d=\lceil D\log(2M)\rceil\)。这时
\[
 \boxed{\quad
 \limsup_m X_m=\infty
  \quad\Longleftrightarrow\quad
  \exists D\in\mathbb N_{>0},\quad
   \liminf_{M\to\infty}\limsup_m\liminf_{\rm orig}
            {\cal D}_{M,d}(s)>0 .
 \quad}                                                           \tag{DPE87}
\]
若无界，沿发散列用 DPE74、85，取 \(D\) 足够大便使噪声上端小于同根下端的一半。若有界，DPE86 先增 \(M\)，再增 \(B_0\)、降 \(\eta\)。最内限号也可改上极限。若不愿预调 \(D\)，可取 \(d=\lceil\log^2(2M)\rceil\)，两侧误差都趋零。

反过来，任何 \(d\) 位报告在同一批中使用相同的规则，只要两份启动报相同的字，二者各自都不能以正得分胜出。对所有 \(M\) 个目标取平均，每个字至多贡献一份，因而
\[
                {\cal D}_{M,d}(s)\le 2^d/M .
                                                                  \tag{DPE88}
\]
这里用最大值与零再比较，避免同一负分被乘二后变得更小。故此项真启动辨认任务若保住固定正得分，报告至少需要 \(\log_2 M-O(1)\) 位。DPE87 达到同阶，且不随层的热秩另付位数。代价仍有公共方向表和片上计算 DPE81 所需的物理谱。它们不计入每次报告的长度。

### 11.3　一般正峰，任意小的固定指数

返回 DPE1 的长管，原轴 \(N\) 个格点，取同一片 \(k=0\)。对任意给定 \(\zeta>0\)，可在充分大 \(T\) 把正峰检验的报告位数和打分核秩压到 \(e^{\zeta T}\) 以内。辅助时长系数也随 \(\zeta\) 选择，保持严格正且不依赖 \(T\)。取常数 \(\alpha,c,B_1>0\)，令
\[
 \begin{gathered}
   3\alpha<\zeta,\quad d=\lceil e^{3\alpha T}\rceil,\quad
   s=cN^2,\quad B=B_1 T,\quad \tau_*=\tfrac14 e^{-\alpha T},\\
   \Delta_T=
   \Pr_{\rm lag}\{C_d\ge\tau_*\}-\Pr_{\pi^2}\{C_d\ge\tau_*\}.
 \end{gathered}                                                     \tag{DPE89}
\]
若 DPE5 成立，选 \(2\alpha<\gamma\) 及 \(0<\nu\le1/4\) 使 \(50\nu C_R<\alpha/2\)，其中 \(\log R\le C_R T\)。取 \(b=\lfloor\nu N\rfloor,\ D_*=1,\ c=\nu^2/2048,\ B_1=2(C_R+2\alpha)\)。在充分细的相容格上 \(b\ge\nu N/2\)，DPE27、31 给
\[
   \sigma\log r\le50\nu C_R T<\alpha T/2,\qquad
   \Pr_{\rm lag}\{A< e^{-\alpha T}\}\le e^{-\alpha T/40},
   \qquad E_{\pi^2}\bar A\le e^{-\gamma T}+2e^{-2\alpha T}.
                                                                  \tag{DPE90}
\]
好的真对有 \(\Phi(\bar A)\ge2\tau_*\)。独立底下把 \(\bar A\ge\tau_*/2\) 的质量用末式上控。两边再付 DPE84 的 \(2e^{-d\tau_*^2/8}\) 各一次，故沿同一列 \(\Delta_T\) 趋一，误差指数小。

若无峰，DPE6、41–42 使同根 \(A\to1\)，独立 \(A\) 趋于一处质量 \(1/k_*\) 的零一分布。对每个固定 \(T,B>0\)，有 \(E h_B^2\le(R-1)/(e^{B/2}-1)\to0\)，故 \(\bar A\) 同限。固定 \(T,d\)，给定片后得分通过的概率是 \(\Phi(\bar A)\) 的连续二项多项式。故依序取限，\(\Delta_T\to1-1/k_*\)，零相关时的误报由 DPE84 消失。因此
\[
 \boxed{\quad
 \limsup_m b_m>0\quad\Longleftrightarrow\quad
 \forall\zeta>0\ \exists \alpha,c,B_1>0,\quad
 3\alpha<\zeta,\qquad
 \liminf_T\limsup_m\liminf_{\rm orig}\Delta_T=1 .
 \quad}                                                           \tag{DPE91}
\]
这给全部普通正峰的小秩打分检验。没有在**同一个**固定 \(c\) 上令 \(\zeta\) 趋零，也没有让这组符号函数本身保留物理谱截断。DPE49 度量的是原片提升的收缩投影，和 DPE83 的非线性读法没有冲突。

## 12　按步内梯度费用分配读数，扩大一般正峰的时间范围

本节仍在 DPE1 的长管上。DPE20 对不同的 \(u\) 代价不同。保留这个差别，把 DPE15 的幂和步内权同时改掉。置
\[
 \begin{gathered}
 a_0(u)=2((1-u)^2+u^2)+12\min(u,1-u)^2,\qquad
 I_0=[1/512,511/512],\quad H_0=\int_{I_0}a_0(u)^{-1}du,\\
 v=\frac{j-1+H_0^{-1}\int_{1/512}^u a_0(y)^{-1}dy}{b},
 \qquad q(v)=\cos^2(\pi v/2),\quad
 w(v)=-q'(v),\quad w(v)^2=\pi^2 q(v)(1-q(v)).
 \end{gathered}                                                     \tag{DPE92}
\]
这里 \(\pi\) 在三角函数中为圆周率。\(a_0\) 在前两个四分之一段的均值分别为 \(11/6,17/6\)，后两段对称。对倒数作 Jensen，再扣去两小段，因 \(a_0\ge1\)，有
\[
 H_0\ge 3/11+3/17-1/256>4/9,\qquad
 \kappa_0=b^2/45\le H_0 b^2/(2\pi^2).
                                                                  \tag{DPE93}
\]
末项只用 \(\pi<22/7\)，可由 \(\int_0^1 x^4(1-x)^4/(1+x^2)\,dx=22/7-\pi\) 直接核对。

将 DPE16 的 \(du/(bl)\) 换成 \(dv=du/(bH_0a_0(u))\)，仍在各步外段保持幂固定。DPE17–19 按原证明成立。记 \(R(u)\) 为两臂各步在固定 \(u\) 的卷后梯度之和，其中每项先乘 \(w(v)/(bH_0a_0(u))\)。在这一个 \(u\) 上先用 DPE19 和每片至多两次，得到
\[
 \begin{aligned}
 |R(u)|^2&\le
  \frac1{b^2 H_0^2 a_0(u)}
       \sum_{\pm,j} w(v)^2 E_{\rm br}|\nabla_z\ell_{\pm,j,u}|^2,\\
 \Gamma(\log g)&\le \beta^{-1} H_0\int_{I_0}a_0(u)|R(u)|^2du\\
 &\le \frac{\pi^2}{\beta b^2 H_0}
           \sum_{\pm,j}\int_{I_0}q(v)(1-q(v))
                       E_{\rm br}|\nabla_z\ell_{\pm,j,u}|^2du .
 \end{aligned}                                                     \tag{DPE94}
\]
第二步为加权积分 Cauchy。故 DPE21、28、31、32 都能取 \(\kappa=\kappa_0\)，DPE27 的 \(b^2/32\) 换成 \(4b^2/45\)。两臂不等长时各用自己的 \(v\)，先在第一行对各项保留自己的 \(b^{-2}\)，再用短臂上界，DPE59 也能扩大。这里没有改变原扩散的边速率。

明确取 \(N\ge57000,\ b=\lfloor N/750\rfloor\ge N/760,\ D_*=2\)。在 DPE5 上有
\[
 \begin{gathered}
 2^{-25}N^2\le b^2/58
       \le (4b^2/45)(2\log3-2),\qquad
 n=29,\quad \sigma=17,\quad \sigma\log r\le (68/75)L .
 \end{gathered}                                                     \tag{DPE95}
\]
因为 \(58\cdot760^2<2^{25}\)，且 \(\log3\ge1+1/12+1/80+1/448\)，后者只需积分 \(2/(1-t^2)\) 至 \(1/2\) 的前四项。于 \(0<s\le 2^{-25}N^2,\ |k|\le b\) 有
\[
 \boxed{\begin{aligned}
 \Pr\{A_k<K^{-143/150}\}&\le K^{-7/4350},\\
 \Pr\{\imath_s^{(k)}<(7/300)L\}
      &\le K^{-7/4350}+K^{-7/300},\qquad
 I(U:V)\ge(7/75)L .
 \end{aligned}}                                                    \tag{DPE96}
\]
首行按 \(143/150-68/75=7/150\) 结算，第二行仍在好事件上用 DPE4。于是 DPE38 的全部正峰判别在此时段保持。对 \(k=0\)，DPE40 取交叉阈值 \(K^{-293/300}\)，同根与交叉的乘积比至少 \(K^{7/150}>2\) 于充分大的 \(K\)，故 DPE42 也保持。在固定 \(s=2^{-25}N^2\) 的 DPE49 取足够大的新 \(C\)，下端改为 \(\frac12 p_0^{60} K^{7/75}\)，因为 \(\sigma\log r\le(68/750) C_R T\)，两种尾扣费仍可压低。DPE53 取 \(z=\gamma T/30\) 则 \(H\le(47/50)L\)。故 DPE51、54 的量词也成立。扩大时长的代价是这些指数降小。没有把 DPE96 推到任意固定的 \(s/N^2\)。

## 13　结论的范围与离线复核

| 要排除的分支 | 已证明的必要现象 | 仍需从实际 Wilson 作用证明的反向量 |
|---|---|---|
| 所有普通正峰 | DPE36、96 真滞后信息密度及 DPE38、42 双向判别 | 例如在同一时段给出 DPE42 的严格正下端，或使 DPE38 的超阈概率无法趋一 |
| 所有普通正峰 | DPE49、51 联合低谱秩与 DPE91 二进制报告 | 一组正质量片集上的低谱重叠次指数上端，或某个正的 \(\zeta\) 下排除 DPE91 的满分差 |
| 无界热秩 | DPE46、59 的任意固定时长及实际物理对径 | 例如在这只盒上证明四开配分比较有正失率下端 |
| 无界热秩 | 换轴后的 DPE73 正物理窗心列、DPE78 与 DPE87 的长期读数 | 限制同一能窗内几乎等距的重叠维数，或压低相应实际得分 |

本轮没有证明上表的反向物理估计。没有验证普通 S1、单尺度 32、指定支撑相的质量隙，也未把辅助低谱解释为物理谱。辅助时间全按原生成元 DPE2 归一。全篇不要求 PA2。

在本目录内可复核

~~~sh
python3 -IB check.py
python3 -IB check.py --lean
~~~

[check.py](check.py) 使用本机 Python、NumPy，另选本地 Lean 4.32.0 和既有 Mathlib 缓存。先验算式号、内链、有理系数与 3771 行条件表。四组二态传递各枚举全部 \(2^8\) 条圆配置，独立构造可逆跳链的正级数和谱分解。216 组路径比较、1728 组压缩谱检查中用同一完整启动再分支，两种读法另在 24 组带位参数上与独立补外弧区分。另验 384 组整表得分、36 组联合投影及 240 组正窗刷新。二进制部分在平面沿全部角扇区积分，再对公共方向的 1764 个多项分布计数分别验最大竞争分、同码和平手。

连续标量检验另算向后热式、桥协方差、单位四元数和周期 Fourier 热流，包括 DPE92 的 48 组加权桥和 DPE64 的 72 个实空间滞后。数值检查使用固定种子和脚本内的误差界。有限跳链、片刷新和高斯均为公式交叉检查，没有做生产 Wilson 模拟。

[Audit.lean](Audit.lean) 包含 124 条证明。覆盖有限正表的 Jensen 与换底、融合幂、导数配方、时间原函数、截断谱矩的热下端、得分、角权重、加权 Cauchy 和选参。以单线程将警告作错误，逐条核对公理只来自标准库的命题外延、选择和商。原四维条件分解、桥上的热积分、紧群扩散、谱投影与物理先后限仍以本文数学证明和已列输入为准。
