# 自由高斯原格校验开窗和系数

此例检验仅由低窗见证、正转移、单位速度及远距乘积得到的幂次。
它是实标量高斯场。没有紧单群、规范对称或相对曲率算子 \(C\)，
不对指定 Wilson 场的物理隙作反例。

## 1　实际正转移和局域信号

取周期 \(R=Na\) 的四维格，\(N\) 为偶数，
每点实变量 \(\varphi_x\)，固定 \(m>0\)，概率密度正比于
\[
 \exp\! \left[-\tfrac12 \varphi^\top Q\varphi\right],\qquad
      Q=(am)^2 I+\sum_{\alpha=0}^3 (2I-S_\alpha-S_\alpha^*).
\]
\(S_\alpha\) 是单位平移。沿任一轴的转移为两侧乘实正势权的高斯卷积，
因此是正自伴转移。标量配置生成元
\[
       Y=a^{-2}D^*D
          =a^{-2}[-\Delta_\varphi+(Q\varphi)\cdot\nabla_\varphi],
                     \qquad D=\nabla_\varphi .
\]
一形式上的对应算子为 \(D^*D\otimes I+Q\)。
空间标号上只有八个平行近邻，各非对角范数为一。
平滑一 Lipschitz 距离的半行平方和至多 \(1+O(a)\)，
[SPEED §5](../physical-speed94/SPEED.md) 的证明可直接用确定性权，
没有坏事件或配置导数损失。乘积近似 [HEAT (H2)](HEAT.md)
也适用，用八个最近邻的 \(16a^{-2}(\cosh(qa)-1)\) 代替其 \(c(a,q)\)。
这些分部积分可先用光滑高斯可积词再按收缩延拓。

为核对真实的有界正谱见证，取实 \(g\in C_c^\infty(\mathbb R^3)\)，
\(\int g\ne0\)。令 \(L_t=a^2\sum_{\mathbf x}g(\mathbf x)\varphi_{t,\mathbf x}\)。
在充分大的原盒，支架装入一个固定物理小盒。
设 \(\widehat g_a(p)=a^3\sum_{\mathbf x}g(\mathbf x)e^{-ip\mathbf x}\)，
\(p=2\pi j/R,\ -N/2\le j_\alpha<N/2\)，此处 \(j\) 三维。
令
\[
    E_a(p)^2=m^2+4a^{-2}\sum_{\alpha=1}^3\sin^2(ap_\alpha/2),
      \qquad \alpha_p=2\operatorname{arsinh}(a E_a(p)/2).
\]
在时间轴上解单个频率的二阶差分，
\(2\cosh\alpha_p=2+a^2 E_a(p)^2\)，
无限线 Green 函数为 \(e^{-\alpha_p|l|}/(2\sinh\alpha_p)\)。
周期化得到
\[
 C_{a,R}(t)=\mathbb E(L_0 L_t)=\frac1{R^3}\sum_p|\widehat g_a(p)|^2
    \frac{a}{2\sinh\alpha_p}
       \frac{e^{-t\alpha_p/a}+e^{-(R-t)\alpha_p/a}}{1-e^{-R\alpha_p/a}} .
\]
先固定盒细化。每次在 \(|p_\alpha|\) 最大方向作离散分部积分，
用 \(|1-e^{iap_\alpha}|\ge 2a|p_\alpha|/\pi\)
可给 \(\widehat g_a\) 任意固定阶共同衰减。
且 \(a/\sinh\alpha_p\le1/m\)。
再令 \(R\to\infty\)，得
\[
        C(t)=\int_{\mathbb R^3}
              |\widehat g(p)|^2\frac{e^{-t\sqrt{m^2+|p|^2}}}
                          {2\sqrt{m^2+|p|^2}}\,\frac{dp}{(2\pi)^3}.
\]
取有界局域读数 \(\sin L_t\)，其二点函数极限是
\(e^{-C(0)}\sinh C(t)\)。展开奇次幂得到正测度，
一次项在每个 \((m,m+\epsilon)\) 中有质量，
整份测度在 \((0,m)\) 上为零。
有限圆上的同一公式用 \(C_{a,R}\)。一次项在任意严格放大的固定正窗中
给出同一提取的正下端，保留正反两个跃迁号。
高斯谱的物理正隙是 \(m\)。
也可逐空间频率按 Hermite 展开时间核，
矩形协方差给一步相关 \(e^{-\alpha_p}\)，
正根对应从一次到高次的整数和，最小正能量趋于 \(m\)。

## 2　计数和临界例

在配置空间作正交实模变换，逐模用一维高斯 Hermite 多项式，
可得 \(Y\) 的全部特征值
\[
       \sum_{j} n_j\varepsilon_j,\qquad
       \varepsilon_j=m^2+4a^{-2}\sum_{\alpha=0}^3\sin^2(\pi j_\alpha/N),
            \qquad n_j\in\mathbb Z_{\ge0}.
\]
此处 \(j\) 四维。共轭频率对对应两个实模，计数等于所有格频的总数。
一维标准化后 \(-d^2/dx^2+x\,d/dx\) 在第 \(n\) 次
Hermite 多项式上给 \(n\)，张量积给出上述和及重数。

对任意固定 \(u>m^2\)，当 \(R\to\infty\) 且每盒充分细时有
\[
   \#\{\operatorname{spec}_{\rm mult}(Y)\cap(0,u]\}
                  \asymp R^{4(\lceil u/m^2\rceil-1)} .              \tag{F1}
\]
实模的能量满足
\[
       m^2+\frac{16|j|^2}{R^2}
         \le\varepsilon_j\le m^2+\frac{4\pi^2 |j|^2}{R^2}.
\]
每个固定阈值上的单模数至多 \(O(R^4)\)。
固定粒子数 \(l\) 且 \(l m^2<u\) 时，
有 \(\asymp R^4\) 个可选模各自能量严格小于 \(u/l\)，
取其中 \(l\) 个不同模就有 \(c_l R^{4l}\) 种占用。
反向按有重组合给 \(O_l(R^{4l})\)。
若 \(u=k m^2\)，恰好 \(k\) 个粒子的部分只允许一个零动量模占满，
故主幂由 \(k-1\) 个粒子给出。\(u=m^2\) 时恰有一个正能方向，
\(u<m^2\) 时没有正能方向。

因此若把 [POWER (13)](../physical-speed94/POWER.md)
中物理谱窗的上端擅自闭合到物理谱底 \(m=\lambda/\sqrt k\)，
单凭谱底达到该值，无法推出 \(R^{4k}\) 个配置低根。
这里指**谱与闭窗相交**的解释。
若另要求在端点本身有正的谱投影，本例无限体积的端点并无原子，
因而未检验那项更强前提。
对幂上界为 \(O(R^b)\) 的推论，取 \(k=\lfloor b/4\rfloor+1\)
及 \(m=\lambda/\sqrt k\)，则 (F1) 的幂 \(4(k-1)\le b\)。
仅用这些一般信息不能把 (14) 的数值再增大。

## 3　增长窗的主系数

若 \(u=u_R\to\infty,\ u_R=o(R^4)\)，高斯同一计数 \(N(u)\) 满足
\[
      \log(1+N(u))=(m^{-2}+o(1))\,u\log(R^4/u).                     \tag{F2}
\]
对 \(s>0\)，所有重数均保留时
\[
  \log(1+N(u))
     \le su-\sum_j\log(1-e^{-s\varepsilon_j})
     \le su+\frac{C e^{-sm^2}}{1-e^{-sm^2}}(1+R/\sqrt s)^4 .
\]
末式由上节单模下端和一维高斯求和按四根轴相乘。
取 \(s=m^{-2}\log(R^4/u)\)，最后一项 \(O(u)\)。
反向固定 \(0<\delta<1\)，取
\(l=\lfloor(1-\delta)u/m^2\rfloor\)。能量至多
\(m^2/(1-\delta)\) 的模数至少 \(c_\delta R^4\)。
从中取 \(l\) 个不同模，占用数至少
\((\lfloor c_\delta R^4\rfloor/l)^l\)。最后令 \(\delta\downarrow0\)
即得 (F2)。在 \(u=R^{o(1)}\) 且 \(u\to\infty\) 时，
[GROW (D2)](GROW.md) 的系数 \(4/m^2\) 正好达到。
对非零幂增长的 \(u\)，(F2) 仍比该普遍下界大。
