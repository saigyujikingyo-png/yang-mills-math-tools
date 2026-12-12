# 电缝系数的局部反自伴部分

对 [SEAM (1)](SEAM.md) 的原三片，用普通时间方向的一步转移。空间块仍只要求边集互不相交。本页给出全部局部收缩算子的联合上端。它允许依远片逐点选择算子。最后的常数对群、步长、块的大小和数目统一，细化误差先在固定盒且块数有界时取极限。

## 1　一步转移的四份特征

将时间缝上的每根时间键写成两根独立 Haar 键的相对乘积。记两片在缝中共同坐标下的空间变量为 \(X=g\cdot y,\ X'=g'\cdot y'\)。给定两端时须以电面权重重新加权两半键，与原三片的积分相符。转置交换两片及两组半键。对 (1) 的正反两概率，给定 \(x,y,y'\) 后所用的辅助条件分布相同，故这个扩充保持对数比、几何均值和平方 Hellinger 距离。

令标准实高斯的 \(L^2\) 空间为每边的特征空间，记
\[
 s_X(z)=\exp\{\sqrt{\beta/4}\,X\cdot z-(\beta/4)|X|^2\},
 \quad\|s_X\|=1,\quad
 \kappa(X,X')=\langle s_X,s_{X'}\rangle
              =e^{-\beta|X-X'|^2/8}.
\]
积边时各边取张量积，记法不变。四次幂 \(q=\kappa^4\) 正是单步电核，常数因子吸收到归一中。置
\[
       W h=d\int dy\,M(y) h(y)\int dg\ s_{g\cdot y}^{\otimes4},
                        \qquad W^* W=T,                             \tag{17}
\]
其中 \(M\) 为片磁面半权，\(d>0\) 按原真空本征值与电核常数确定。第二个等号来自两半键的相对 Haar 乘积。这里 \(W\) 作用在整片实 \(L^2\) 上，所有规范平均保留在 (17) 中。

记 \(\pi(x)=K_R(x,x)/Z_R\) 为原整片密度。仍写 \(c=R-l-a\)，令 \(K_j(x)=K_j(x,\cdot)\)。取 \(M_0\) 个互不共边的块 \(\Lambda_i\)。在第 \(i\) 个块只留下**第一份**特征，定义迹类算子
\[
 B_{li}(x)=\frac{
    \operatorname{Tr}_{\rm rest}
      |W K_c(x)\rangle\langle W K_l(x)|}
         {Z_R\,\pi(x)},\qquad
 \rho_{li}(x)=\left\|\frac{B_{li}(x)-B_{li}(x)^*}{2}\right\|_1 .
                                                                        \tag{18}
\]
整迹为一，\(B_{li}\) 未必对称或正。取实反自伴收缩 \(A_i=A_i(l,x)\) 作用在所留空间，定义实值函数
\[
 r_i=\frac{\langle s_{X,i},A_i s_{X',i}\rangle}
                   {\kappa(X_i,X_i')}.
\]
下标 \(i\) 表示限制到该块。它在转置下变号。按 (17) 展开即有
\[
       E_{\omega_l}[r_i\mid x]=\operatorname{Tr}(A_i B_{li}(x)),
 \qquad \sup_{A_i}|E_{\omega_l}[r_i\mid x]|=\rho_{li}(x).            \tag{19}
\]
最后一步是迹范数对偶，对任意实收缩可取反自伴部分。可测选择可用一列稠密的有限秩实反自伴收缩逼近上确界。无需对 \(A_i\) 施加可微性或局部规范不变性，式 (17) 已自动平均坐标依赖。函数 \(r_i\) 可能很大，后续不能直接看成幅度至多一的词。

## 2　主上界

令 \(u,v,t\) 满足 [SEAM §1](SEAM.md) 的余量要求，在固定盒且 \(J=J_R(t)\le J_*\) 的任意细化中，
\[
 \boxed{\quad
        \sum_{l=u}^{v-a}\sum_{i=1}^{M_0}
               \int \pi(x)\rho_{li}(x)^2\,dx
                   \ \le\ J_R(t)+o_{R,J_*,M_0}(1) .\quad}            \tag{20}
\]
求和步长 \(a\)。即使算子可由远片 \(x\) 决定、各块可随 \(l\) 改变，右侧仍只有一次整圆曲率。对给定几何及原片读数，可直接从转移计算左侧。没有计入斜环或绝对热熵。

先证一个截断版本。在 [SEAM (3)](SEAM.md) 的 \(\eta_l\) 中，固定 \(x\)。任取实系数 \(\lambda_i(l,x)\)。多项式
\[
 p(z)=1+2z+2z^2\ge1/2
\]
与 \(r_i\) 组合后，原电核乘上 \(p(\lambda_i r_i)\)，对应在该块的前两份特征间插入
\[
 L_i=(I+\lambda_i A_i)\otimes(I+\lambda_i A_i)
                       +\lambda_i^2 A_i\otimes A_i .
\]
这里利用了相同的四份及未变动各份的内积。反自伴性给
\(\|I+\lambda_i A_i\|^2\le1+\lambda_i^2\)，故
\(\|L_i\|\le1+2\lambda_i^2\)。不同块的插入相乘即为张量积。由 [SEAM (4)](SEAM.md) 两边为同一个向量 \(W h_{l,x}\)，得到
\[
 \int\prod_i p(\lambda_i r_i)e^{-2\sum_i\lambda_i^2}\,d\eta_l
                         \le\int d\eta_l\le\int d\alpha_l .
\]
指数系数只出现一次。对数 Jensen 及 (3) 给
\[
 \sum_l\int \sum_i[\log p(\lambda_i r_i)-2\lambda_i^2]\,d\alpha_l
                       \le J/2+o_{R,J_*}(1).                        \tag{21}
\]

真 \(\omega_l\) 下，\(r_i^4\) 对应在整块四份同时插入 \(A_i^{\otimes4}\)。即使 \(A_i\) 依赖 \(x\)，逐 \(x\) 取范数后再对 \(x\) 用 Cauchy 得
\[
 \begin{split}
 E_{\omega_l}[r_i^4\mid x]
    &\le \frac{\sqrt{K_{2l+a}(x,x)K_{2c+a}(x,x)}}{Z_R\pi(x)},\\
 E_{\omega_l} r_i^4
    &\le \exp\{J_R(2l+a)/2\}\le e^{J_*/2}.                          \tag{22}
 \end{split}
\]
两时距和为 \(2R\)。所有出现 \(e^{J_*/2}\) 的项只用于固定盒细化。

任取 \(|\lambda_i|\le N\sqrt a\)，\(N\) 在固定盒内先固定。全实轴有
\(\log p(z)=2z+O(|z|^3)\)，因为零处二阶项恰消失，在 \(|z|\) 大处只需粗估。由 (22) 三次余项求和为 \(O_{R,J_*,M_0,N}(\sqrt a)\)。好集上的线性项可补回 \(\omega_l\)，由 Cauchy、(22) 和 \(\omega_l(E_l^c)=O_{R,J_*}(a^2)\) 得相同阶误差。负的二次项可直接补全。因此
\[
 \sum_{l,i} E_\pi[2\lambda_i\operatorname{Tr}(A_i B_{li})
                                  -2\lambda_i^2]\le J/2+o_{R,J_*,M_0,N}(1).
\]
逐点选到 (19) 的正上确界，并取
\(\lambda_i=\min(\rho_{li},N\sqrt a)/2\)，得
\[
       \sum_{l,i} E_\pi\min(\rho_{li}^2,N^2a)
                           \le J+o_{R,J_*,M_0,N}(1).                \tag{23}
\]
要从 (23) 得 (20)，需防止 \(\rho_{li}^2/a\) 随细化集中到极稀有的远片。

## 3　逐行的包络与一致可积性

以下用 [ARC (1)–(5)](../arc-pressure62/ARC.md) 在 \(r=R\) 的记号 \(C_j=e^{mj}K_j,\ D_j=C_j/\sqrt{e^{mR}Z_R}\)，\(m=-(\log Z_R)'\)。引入
\[
 d_z(x)=\frac{C_z(x,x)}{e^{mR}Z_R\,\pi(x)},\qquad
 b(x)=1+d_{t+1/2}(x)+d_{2R-t-1/2}(x).
\]
对角核用正谱定义。若原空间片特征函数为 \(\psi_j\)，则 \(d_z(x)\) 是 \(e^{(m-E_j)(z-R)}\) 对权重
\(e^{-RE_j}|\psi_j(x)|^2/(Z_R\pi(x))\) 的平均。故取 \(0<\delta\le1/(4R)\)，由 Jensen 和 ARC 的切线上端，
\[
 E_\pi d_z^{1+\delta}\le \exp L_R(R+(1+\delta)(z-R))\le e^{J_*},
 \qquad E_\pi b^{1+\delta}\le C_{R,J_*}                             \tag{24}
\]
对上述两个 \(z\) 成立。任一内点读数 \(d_z\) 由凸性上控到两端之和。尤其 (22) 第一行至多为 \(b(x)\)。

令 \(B_0(x,y)\) 为 ARC 中的公共包络。它可取成满足
\[
        \int B_0(x,y)^2\,dy\le C_R\,\pi(x)b(x) .                    \tag{25}
\]
确实，时间区间取 \([t/2+1/2,R-t/2-1/2]\)，包含所需 \(l,c,l+a,c+a\) 及固定小邻域。逐行对核及其前三阶导数用 Parseval 得
\[
 \int |\partial_j^k D_j(x,y)|^2dy
 =\sum_n\frac{|m-E_n|^{2k}e^{2j(m-E_n)}|\psi_n(x)|^2}
                    {e^{mR}Z_R}\le C_k\,\pi(x)b(x).
\]
这里 \(2j\) 离两个用于 \(b\) 的端点至少 \(1/2\)，可在各半轴以该余量吸收多项式。沿实区间对更高一阶导数取绝对值积分，连同端点值，给 (25)。整格非负及 Glaeser 估计与 ARC 相同。只有这一行需保留固定物理余量。

固定 \(x\)，写 \(F=D_l,\ G=D_c,\ F_+=D_{l+a},G_+=D_{c+a}\)，
\(p_0=FG_+,\ p_1=F_+G\)，两者对 \(y\) 的积分均为 \(\pi(x)\)。由 ARC (4)，
\[
       |p_0-p_1|\le C_R a\sqrt{p_0+p_1}\,B_0 .                      \tag{26}
\]
例如 \(F|G_+-G|\le C_R(a\sqrt{FG}B_0+a^2B_0^2)\)，另项同理。
由 \(G\le C_R(G_++a^2B_0)\) 可在此上端以 \(p_0\) 替换 \(FG\)，仍留二阶项。在 \(p_0+p_1<a^2 B_0^2\) 用 \(|p_0-p_1|\le p_0+p_1\)，在其余处吸收二阶项，即得 (26)。

置 \(\phi=\operatorname{clip}(\log(F/G),\pm2|\log a|)\)。
在 \(0\le h\le2|\log a|\) 及 \(|\phi|>h\) 时，\(F,G\) 至少一个小于 \(e^{-h}B_0\)。由 ARC (4)，相应的加一步值也至多 \(C_R e^{-h}B_0\)。故
\[
 \int_{|\phi|>h}\frac{p_0+p_1}{\pi(x)}dy
       \le\min(2,C_R e^{-h}b(x)),\qquad
 \int\frac{p_0+p_1}{\pi(x)}\phi^2dy\le C_R(1+\log b(x))^2 .
\]
对超过截断的 \(h\) 左侧为零。把 ARC (5) 的证明保留在给定 \(x\) 的条件下，平方 Hellinger 距离 \(H_l(x)^2\) 于是满足
\[
 \begin{split}
 H_l(x)^2
 &\le \frac{\int(p_0-p_1)\phi\,dy}{2\pi(x)}+ C_R a^2 b(x)\\
 &\le C_R a\sqrt{b(x)}(1+\log b(x))+ C_R a^2 b(x).
 \end{split}
\]
最后一步用 (26)、(25) 和 Cauchy。又 \(H_l(x)^2\le2\)，故可将第二项改为 \(\min(2,C_R a^2b(x))\le C'_R a\sqrt{b(x)}\)。

由于 \(r_i\) 反对称，先把期望写为正反概率差的一半，再对平方根差用 Cauchy，得
\[
 \begin{split}
 |E_{\omega_l}[r_i\mid x]|^2
 &\le H_l(x)^2 E_{\omega_l}[r_i^2\mid x],\\
      \rho_{li}(x)^2/a
 &\le C_R b(x)(1+\log b(x)).                                      \tag{27}
 \end{split}
\]
第二行用 (22) 的逐行上端及 (19)。由 (24)，(27) 右端在原片上具有统一的 \(1+\delta/2\) 次矩。于是 (23) 左端去截断的差至多 \(C_{R,J_*,M_0}(v-u)N^{-\delta}\)。先固定 \(N\) 让 \(a\) 细化，再取 \(N\) 大即得 (20)。

## 4　读数的物理量级

若 \(v-u=1\)，单块在这段的均方量是 \(a\sum_l E_\pi(\rho_{li}/\sqrt a)^2\)。对有同样分布的 \(M_0\) 个平移块，(20) 直接乘出 \(M_0\)。例如存在同一组固定物理块、\(c_0>0,\ g_1>0\)，沿所取充分大盒和充分细格有
\[
       \sqrt a\,\sum_l E_\pi \rho_{l1}\ge c_0 e^{-g_1 u},
                 \qquad u=2+a\lceil t/(2a)\rceil,\quad v=u+1,     \tag{28}
\]
则 Cauchy 及三维平移给 \(J_R(t)\ge c R^3 e^{-g_1t}\)。如 [POSTERIOR §3](POSTERIOR.md)，只在该下端的反证子列上需要 \(J_*\)。也可直接用均方下端。这里 (28) 是额外的可测比较。一个厚带上存在低能跃迁不立即保证某单份局部电缝系数有此量级。
