# 真首值的两种局部截断与删片夹角

沿用 [TRANSFER (111)](TRANSFER.md)。第一种截断缩短空间边长，误差按空间格点数归一。第二种截断只改变每个基本面的多项式次数，控制绝对误差。两种均可逐盒使用。若格距趋零，须把下文的体积和步宽因子一起计入。

## 1　空间截断只付截面首值差

固定 \(r<s,\ d=s-r\)。记 \(\ell_0=\ell(s,s,s)\)，\(P_*=d[\ell(r,s,s)-(r/s)\ell_0]\)，且 \(s\le X_1\le X_2\le X_3\)，\(V=X_1X_2X_3\)。则
\[
 \boxed{\quad
  0\le\frac{\ell_0}{s^3}-\frac{\ell(\mathbf X)}V
       \le\frac{P_*}{s^2d^2}(1+b_1+b_1 b_2),\qquad
        b_i=\frac{s(X_i-r)}{d X_i}\in[1,s/d].
 \quad}                                                            \tag{127}
\]
事实上，固定 \(Y,Z\)，记
\(\psi(u)=\ell(u,Y,Z)-u\lim_{v\to\infty}\ell(v,Y,Z)/v\)。
由凸性及 \(\ell(u)/u\) 递减，\(\psi\) 非负、递减，且
\[
     P(Y,Z)=d[\psi(r)-(r/s)\psi(s)]
                               \ge(d^2/s)\psi(s).
\]
把 \(s\) 延长到 \(X\ge s\)，每单位体积的减量至多
\(\psi(s)/(s YZ)\le P(Y,Z)/(d^2 YZ)\)。对三根轴依次做，并用 (113) 即得 (127)。短轴先作给这份估计的较小系数。当某根轴无需延长，可删去其对应的整项。

特别 \(s=2m,\ r=m\) 时，右侧至多 \(28 P_*/s^4\)。若 \(m=m_*\) 如[第 62 轮 (92)](../variance62/BOOTSTRAP.md)，则由 (112) 及 \(S(m;2m,2m,2m)\le S_2(m;2m,2m,2m)\) 得 \(P_*=O_G(\log(2+\beta))\)。若实际首值差更小，可直接使用 (127) 的 \(P_*\)。此式只比较同一 \(\beta\) 下的两个有限截面与一个任意大截面，没有把空间缩短后的首值当作原首值。尤其不能把每体积的误差直接用于 (118) 的整盒上端。

## 2　同一有限次数用于全部面

设表示维数 \(q\)，\(\phi(g)=\Re\operatorname{Tr}\rho(g)/q\)。对全部基本面使用
\[
 w_m(g)=e^{-2\beta}\sum_{j=0}^m
           \frac{\beta^j(1+\phi(g))^j}{j!},\qquad
        w(g)=e^{-\beta(1-\phi(g))}.
\]
任取 \(\tau>1,\ u>0\)，令
\[
 m=\max\left(0,\left\lceil
      \frac{2\beta(\tau-1)+u}{\log\tau}\right\rceil-1\right),
 \quad\eta=e^{-u},\qquad \delta_\eta=-\log(1-\eta).
\]
则
\[
            (1-\eta)w\le w_m\le w .                               \tag{128}
\]
确实相对尾数是参数 \(\beta(1+\phi)\le2\beta\) 的 Poisson 变量超过 \(m\) 的概率，以 \(\tau\) 的幂作 Markov 即得。每一项均逐点非负且是非负特征标组合，因为 \(\phi\) 是表示与共轭表示的归一特征标平均。这样有限模型仍有轴交换、逐点严格正的转移核和非负谱。此处无需假定表示忠实。若 \(\beta=0\) 可直接取 \(m=0\)。

记 \(T_m\) 为替换后的一步转移。设原单片有 \(3V\) 条正向空间边，用 \(\rho(g)\) 的 \(2q^2\) 个实坐标表示其单边函数。固定另一端，电核在这一端属于每条边次数至多 \(m\) 的多项式空间，逐顶点 Gauss 平均不增加次数。乘磁面半权不增加像维数。故
\[
          \operatorname{rank} T_m
             \le \binom{m+2q^2}{2q^2}^{3V}.                        \tag{129}
\]
可采用 \(K_m^{1/2} P_{\rm G} M_m^2 P_{\rm G}K_m^{1/2}\) 的非零谱，\(K_m\) 表电卷积乘积，\(M_m\) 为磁半权，\(P_{\rm G}\) 为规范平均。此时所需积分全为有限次 Haar 矩，磁半权的平方根也不要求另作截断。由有限维 Gram 矩阵可去掉相关的单项式。这里给出了有限表示，未声称计算量随 \(V\) 多项式增长。

对每个整数 \(n\ge3\)，逐格应用 (128) 到 \(6nV\) 个面，再令 \(n\) 趋无穷，有
\[
 \begin{split}
 -6nV\delta_\eta&\le F_m(n)-F(n)\le0,\\
 -6V\delta_\eta&\le\ell_m-\ell\le0,\\
 |B_m-B|&\le6sV\delta_\eta,\qquad
 |P_m(Y,Z)-P(Y,Z)|\le6drYZ\delta_\eta .
 \end{split}                                                       \tag{130}
\]
下标 \(m\) 只表示用同一 \(w_m\) 计算。在 \(B=F(r)-F(s)+d\ell\) 中，正负系数按总格点数加权各为 \(sV\)。\(P\) 的两项同理。对 \(W\) 因此只付
\(6V(s+dr\sum_i X_i^{-1})\delta_\eta\)。此处用到了原作用的有向正负项，单独改一个电核的高荷投影可另用[第 56 轮 (5)–(8)](../charge-pressure56/README.md)，两种截断的矩阵不同。

## 3　端片归一以后只损失一阶步宽

设 \(L=2n\)，\(n\ge3\)，\(V=L^3\) 或任意相同的空间格点数。令
\[
       C=F(L-2)+F(L)-2F(L-1),\qquad
       \alpha=\arccos e^{-C/2}\in[0,\pi/2).
\]
截断模型的值为 \(C_m,\alpha_m\)。按[删片约定](../arc-pressure62/LAYER.md)，\(K_j\) 为裸转移的 \(j\) 步核，端面各有半份磁作用。于是
\(\alpha=\angle(K_n,K_{n-1})\)，角在两端片乘积 Haar 的实 \(L^2\) 中取。对整数 \(j=n,n-1\)，两条边界磁半权合成一层，两种模型都有
\[
           e^{-6jV\delta_\eta}K_j\le K_{m,j}\le K_j .
\]
给定正向量 \(y\) 和 \(e^{-v}y\le x\le y\)，有
\(\cos\angle(x,y)\ge 2e^{-v/2}/(1+e^{-v})\)。这由积分 \((x-e^{-v}y)(y-x)\ge0\) 及算几平均即得。球面三角不等式给出
\[
 \boxed{\quad
   |\alpha_m-\alpha|
    \le\sum_{j=n-1}^n\arcsin\tanh(3jV\delta_\eta)
    \le 3(L-1)V\delta_\eta .
 \quad}                                                            \tag{131}
\]
末项由 \((\arcsin\tanh x)'=\operatorname{sech}x\le1\)。若 \(z=\alpha_m+3(L-1)V\delta_\eta<\pi/2\)，则
\[
       \frac C{a^2}\le -\frac{2\log\cos z}{a^2}
                              \le\frac{z^2}{a^2\cos^2 z},
\]
用 \(-2\log\cos z=\log(1+\tan^2 z)\)。相反把 \((\alpha_m-3(L-1)V\delta_\eta)_+\) 代入给下端。此估计直接近似夹角，适于检验小曲率。若按 (130) 分别近似三个对数配分，只能直接得到 \( |C-C_m|\le 12(L-1)V\delta_\eta\)。

例如固定物理 \(R\)，在 \(0<a<1\) 取
\(\eta=a^2/(1+LV)\) 及 \(\tau=2\)。则
\(|\alpha_m-\alpha|/a=O(a)\)，次数 \(m=O(\beta+\log(1/a)+\log(1+R))\)。在 \(\beta\asymp\log(1/a)\) 上，(129) 的每边维数是 \(\log(1/a)\) 的固定次幂。若每盒细化时由有限模型获得 \(\alpha_m/a\) 的统一上界，原模型有相同极限上界，且 \(C/a^2\) 与 \((\alpha/a)^2\) 在此时差趋零。先细化再令 \(R\) 增大仍需各盒上界的 \(R\) 依赖。这是可控近似，尚无证明表明有限模型满足所需指数上端。

