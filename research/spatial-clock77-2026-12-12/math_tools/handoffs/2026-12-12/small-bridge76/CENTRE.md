# 任意三周期的原核穿越和中心角色下端

沿用 [BLOCK](BLOCK.md) 的 \(h=\beta^{-1/2}\)，只假设 \(4\le L_i\le L=\max_i L_i\)。群为紧连通简单李代数的矩阵群，度量来自指定忠实酉表示。写 \(P\) 为全部站点的 Gauss 平均，\(T_h=PB_hP\)。\(Z=Z(G)\)，中心三元组群 \(\mathcal Z=Z^3\)，\(\xi_i(z)\) 表只沿 \(i\) 方向有中心值 \(z\) 的元。设 \(\lambda_0,\psi\) 是实际转移的首值与正归一真空，\(\lambda_\chi\) 是非平凡中心特征标 \(\chi\) 的物理首值。
用 [AXIS (1)–(6)](../spatial-flux76/AXIS.md) 的 \(\Phi_i,U_i,S_i(z)\) 写
\[
 S_{\chi,L}=\min_{i,z:\,\chi(\xi_i(z))\ne1} S_i(z).
\]
以下证明对每个固定 \(a<1/9\) 和所有 \(L\le h^{-a}\) 一致有
\[
 \boxed{\displaystyle
 -h\log(1-\lambda_\chi/\lambda_0)
       \le S_{\chi,L}+
              C\big(\sqrt h\,L^{7/2}\log(2L/h)+h^{2/3}L^6\big).}       \tag{C1}
\]
因此当 \(L\le h^{-1/50}\) 时右端误差是 \(O(h^{43/100}|\log h|)\)。这里只给分裂的下界，(C1) 并未将反向估计也推广到 \(a<1/9\)。

## 1　轴路可以精确定时

取 \(z\ne1\) 的最短对数 \(a_z\)，让第 \(i\) 向的每根边为 \(\exp(s a_z/L_i)\)，其他边为单位，\(0\le s\le1\)。记场为 \(\Gamma(s)\)。首尾及整条路均平坦，末端可规变到对应中心缝。写
\[
 M_i=V/L_i,\qquad \ell_i=\sqrt V\,|a_z|/L_i,\qquad
 W(s)=\mathcal D(\Gamma(s))=U_i(\exp(s a_z)).
\]
沿用 (6) 中的根论证，最短对数的非零根值均为 \(\pm2\pi\)。故 \(W(s)=n_z\Phi_i(2\pi s)\)，其中 \(n_z=C_{\rm ad}|a_z|^2/(4\pi^2)>0\)。这里只用根值和 (6) 的直线路径积分，它们均不依赖长宽比。

从 (3) 的横动量零项，在 \(|p_0|\le |\theta|/L_i\) 上积分，直接得
\(\Phi_i(\theta)\ge c|\theta|/L_i\) 对 \(|\theta|\le\pi\)。另一方面从 (B2) 和路径长度即有 \(W\le C\sqrt N\,\ell_i\le C M_i\)。所以
\[
 \frac{c}{L_i}\min(s,1-s)\le W(s)\le C M_i .
\]
按 \(dt=\ell_i\,ds/\sqrt{2W(s)}\) 定时，两个端点的时间积分均收敛。反函数给出绝对连续的路径，且
\[
 \begin{split}
 T_*&=\ell_i\int_0^1(2W(s))^{-1/2}\,ds
                         \le C\sqrt{V/L_i}\le C L,\\
 \ell_i&\le C L,\qquad |\dot\Gamma|=\sqrt{2W}\le C L,\\
 \int_0^{T_*}(|\dot\Gamma|^2/2+\mathcal D(\Gamma))\,dt
          &=\ell_i\int_0^1\sqrt{2W(s)}\,ds=S_i(z)\le C L^2 .
 \end{split}                                                       \tag{C2}
\]
末式就是 (6) 的值。无需把正则速度保留至 \(h\to0\) 之后才解除。把路径停驻到 \(\lceil T_*/h\rceil h\)，再于首尾各停一格，步数记 \(n_0=\lceil T_*/h\rceil+2\)。设
\(E_0(h,L)=\sqrt h\,L^{7/2}\log(2L/h)\)。由 [BLOCK (B1)–(B6)](BLOCK.md) 与 \(hm\sqrt N R\le R^2/h+C h^3m^2 N\) 得
\[
 B_h^{n_0}(X,Y)\ \ge\ \Lambda^{n_0}
         \exp[-(S_i(z)+C E_0(h,L)+C R^2/h)/h] .                       \tag{C3}
\]
\(R\) 是两端到上述具体平坦路径首尾表的乘积弦距之和，非到任意代表的距离。(C3) 沿 \(L\le h^{-a},a<1/7\) 成立。若不添两格而用 (C2) 的速度，端点另外付 \(C L R\)。

## 2　端点的两种下端

令 \(d_\eta(X)\) 为 [ROOTS (1019)](../small-flat71/ROOTS.md) 中到中心缝 \(U^\eta\) 的带权逐边距离。固定充分大的 \(M\)，
\[
 \rho=M L^4 h^{2/3},\qquad
 \mathcal G_\eta=\{d_\eta\le\rho\},\qquad
 \mathcal H_\eta=\mathcal G_\eta\cap\{S\le M V h^2\}.
\]
下文取 \(\xi=\xi_i(z)\)，\(l=\min_j L_j\)。

### 2.1　整个近井集

给 \(X\in\mathcal G_\eta,Y\in\mathcal G_{\xi\eta}\)，中心平移后可分别选规使它们离 (C2) 两端的弦距和至多 \(C\rho\sqrt V/l\)。在规变的每站半径 \(h\) 的小球上积分，端点距离增加至多 \(C h\sqrt V\)，平均的总对数费用乘 \(h\) 至多 \(C h V|\log h|\)。这是 \(P B_h^{n_0} P=T_h^{n_0}\) 两端的独立 Haar 平均。由 (C3)，
\[
 -h\log[T_h^{n_0}(X,Y)/\Lambda^{n_0}]
       \le S_i(z)+ C_M(E_0(h,L)+h^{1/3}L^{10}).                      \tag{C4}
\]
因为 \(V/l^2\le L^2\)，末项沿 \(L\le h^{-1/50}\) 至多 \(h^{2/15}\)。若不作 Gauss 平均，(C3) 仍可用于已经接近指定代表的实际两端，不能直接在 (C4) 删掉 \(P\)。

### 2.2　保留主要质量的近井集

在 \(\mathcal H_\eta\) 上可改善端点费用。下文取 \(a<1/9\)。先在所有顶点规变上最小化到中心缝的乘积测地距离，除去中心缝后写成 \(e^p\)，则
\[
 \|p\|\le C\rho \sqrt V/l,\qquad L\|p\|\le C_M h^{2/3}L^6=o(1).       \tag{C5}
\]
第一个界只需测试达到 \(d_\eta\) 的代表。最近点使 \(p\) 正交于普通顶点差，因中心处轨道切向正是这个空间。和 [ROOTS (1024)](../small-flat71/ROOTS.md) 相同，写成
\(p=b+v\)，其中 \(b\) 为常边，\(v\perp\ker C_I\)。

这里有整条径向路径的估计
\[
                   S(e^{t p})\le C S(e^p),\qquad 0\le t\le1.           \tag{C6}
\]
为证它，令 \(\mathcal F(p)=(P_q(e^p)-I)_q\)，
\(C=C_I\)。则
\[
 \mathcal F(t p)=\mathcal F(t b)+t C v+O_G(t^2\|p\|\,\|v\|)
\]
按全表二范数成立，因为导数在小图内离 \(C\) 的算子范数至多常数乘逐边最大坐标。右边两主项正交，前者逐平面方向是常数，后者的和为零。由 \(\|Cv\|\ge c\|v\|/L\) 和 (C5)，在 \(t=1\) 得
\(\|\mathcal F(b)\|+\|Cv\|\le C_G\|\mathcal F(p)\|\)。
最后对小常边 \(A,B\) 有
\[
 |e^A e^B e^{-A}e^{-B}-I|
  =|e^{\operatorname{Ad}(e^A)B}-e^B|
       \asymp |(e^{\operatorname{ad}A}-I)B|\asymp |[A,B]|.
\]
第一比较来自指数局部双 Lipschitz，第二比较用
\(e^{\operatorname{ad}A}-I=(I+O(|A|))\operatorname{ad}A\)。
故 \(\|\mathcal F(t b)\|\le C_G t^2\|\mathcal F(b)\|\)。代回即得 (C6)。若不先处理常边的非交换项，均匀四次余项会削弱 (C5) 允许的增长。

取
\[
                  k=\left\lceil\frac{\rho}{lh}\right\rceil .
\]
在左右两端各用 \(k\) 步，沿此径向路径等分，反向或正向连接固定的中心代表。需要常边形式时对整段作同一固定规变。每个内部表，包括接 (C3) 的两个分点，都在对应表的逐边半径 \(c h\) 球内积分。每步乘积弦距至多
\(C(\rho\sqrt V/(lk)+h\sqrt V)\le C h\sqrt V\)，磁作用由 (C6) 与逐面望远镜至多 \(C_M V h^2\)。最外面各站规变的半径 \(h\) 扰动也符合这一估计。每个额外真核的 \(z_\beta^{-3V}\) 抵一份球体积后至少为 \(e^{-CV}\)，整个拼接一共 \(2k\) 个额外核和 \(2k\) 个球积分。分点到指定代表的距离为 \(O(h\sqrt V)\)，故 (C3) 的 \(R^2/h\) 只付 \(O(hV)\)。用 \(\Lambda\le1\) 和
\[
 hkV\le C(\rho V/l+hV)\le C_M h^{2/3}L^6,
\]
得对同一个 \(n=n_0+2k\)，
\[
 \boxed{\displaystyle
 -h\log[T_h^{n}(X,Y)/\Lambda^{n}]
    \le S_i(z)+C_M(E_0(h,L)+h^{2/3}L^6)
 \quad (X,Y)\in\mathcal H_\eta\times\mathcal H_{\xi\eta}.}            \tag{C7}
\]
端点选择是对给定 \(X,Y\) 的正核积分下端，未要求最优规变或最近点关于端点光滑。

## 3　物理中心特征

证明 (C1) 只需 [第 71 轮 GAP (1032)、(1035)](../small-flat71/GAP.md)。若
\(1-\lambda_\chi/\lambda_0\ge L^3 h^{2/3}\)，(C1) 直接成立，因左边至多 \(C h|\log h|\)。否则取真实物理归一特征函数 \(f\)，并记 \(u=f\) 或 \(\psi\)。由上述两式，
\[
  \int D_1(X)|u(X)|^2\,dX\le C L^4 h^{2/3},\qquad
  \lambda(u)\ge e^{-C V},
  \qquad D_1=\min(1,\min_\eta d_\eta).
\]
磁端乘子和归一电卷积的收缩性还给
\(\|1_{\{S>MVh^2\}}u\|\le e^{CV-MV/2}\)。
于是选固定 \(M\) 足够大，两波在所有 \(\mathcal H_\eta\) 的并上各有至少 \(7/8\) 的平方质量。各井互不交且按中心平移等分质量。又
\(\|\psi\|_\infty\le z_\beta^{-3V}/\lambda_0\le \exp(C V|\log h|)\)，
由正本征式可得。\(nh\le C_M L\)，故
\(nh|\log(\lambda_0/\Lambda)|\le C_M L^4 h^{2/3}\)。因此 (C7) 的下端可把 \(\Lambda^n\) 换成 \(\lambda_0^n\psi(X)\psi(Y)\)，只须增大误差常数。

选达到 \(S_{\chi,L}\) 的 \(\xi\)。写 \(u=f/\psi,\ d\mu=\psi^2 dX\)。对真实 \(T_h^n\) 用 [第 71 轮 (1045)](../small-flat71/CENTRE.md) 的同一真空变换，正核积分只留 \(\mathcal H_1\times\mathcal H_\xi\)。用中心平移将后者拉回，得到
\[
 \begin{split}
 n(1-\lambda_\chi/\lambda_0)
 &\ge 1-(\lambda_\chi/\lambda_0)^n\\
 &\ge \tfrac12 \exp[-(S_{\chi,L}+C_M(E_0(h,L)+h^{2/3}L^6))/h]\\
 &\qquad\qquad{}\cdot
 \int_{\mathcal H_1^2}|u(X)-\overline{\chi(\xi)}u(Y)|^2\,d\mu(X)d\mu(Y).
 \end{split}
\]
最后积分至少为
\(2(1-\max(0,\operatorname{Re}\chi(\xi)))\mu(\mathcal H_1)\int_{\mathcal H_1}|f|^2\,dX\)，由均值的 Cauchy 界得到。有限个中心及特征标给一致正数。吸收 \(O(h\log(2n))\) 即证 (C1)。全程没有在中性局域空间内把此分裂当作质量隙。

