# 全程复合钉桥的原核下界

沿用 [CENTRALIZER](CENTRALIZER.md) 的 \(G,a,\Gamma,\mathfrak k,\kappa\) 和 [QUARTIC](QUARTIC.md) 的 \(E_{\mathfrak k}\)。令 \(S_{\rm seg},T_{\rm seg}\) 为 (G2) 的两个积分限到所取子段。按该定时抽取步长 \(h\)，末端停到下一格，步数 \(n\ge1\)。允许以下两种端点。

* 任意子段，首尾场与该段的实际端点各相差至多 \(h\) 的全表弦距。
* 整条路首尾各另加 \(q=\lceil h^{-1/2}\rceil\) 步停驻，即 \(n=2q+\lceil T_i(z)/h\rceil\)。首尾场在各自的左图中分别为 \(\exp(c+v)\Gamma(s)\)，其中 \(s=0,1\)，\(c\in\ker C_s,\ |c|\lesssim h^{2/3},\ |v|\lesssim h\)。两端的 \(c,v\) 独立选择。

若两端真场记为 \(X,Y\)，则实际未投影 Wilson 核满足
\[
 \boxed{\displaystyle
 -h\log\frac{B_h^n(X,Y)}{\Lambda^n}
       \le S_{\rm seg}+\kappa E_{\mathfrak k}T_{\rm seg}
                                      +O_*(h^{7/10}).}                \tag{B1}
\]
关键是用一份全程的 \(\mathfrak k^3\) 钉桥。下文对它只用时间求和后的增量界。

## 1　参考积分

取 \(\nu=7/10,\ b_0=1/5,\ \delta=h^\nu,\ D=3V\dim\mathfrak g\)。
对 (G3) 的 \(D-m\) 个标架坐标 \(y_j\) 用 [PIN (P6)](../small-bridge77/PIN.md) 的钉端 Gaussian 律，频率平方为 \(\mu_l(s_j)+\delta^2\)，且 \(\max_j|y_j|\le h^{-2/5}\)。另独立取 (Q1) 的 \(m\) 个坐标 \(w_j\)。定义
\[
 x_j=g_j+Jw_j,\qquad g_j=O_{s_j}y_j,\qquad
             \Delta x_j=x_j-x_{j-1},\qquad x_0=x_n=0 .
\]
这两个参考积分的前因子相乘恰为 \((2\pi)^{-nD/2}\)。记乘积总积分为 \(Z\)，归一后的期望为 \(\mathbb E\)，固定有限 \(p\) 阶矩根为 \(\|\cdot\|_p\)。由 [PIN (P7)](../small-bridge77/PIN.md)、(G3)、(Q2) 及 Gaussian 截断尾，
\[
 -h\log Z
 \le nh(F_0+\kappa E_{\mathfrak k})+
             h\sum_{j=1}^{n-1}W(s_j)+O_*(h^\nu).                    \tag{B2}
\]
其中 Gaussian 坐标保留了全部正频率。删去的 \(m\) 个频率恒为零。

记 \(C_j=C_{s_j},\ \Pi_j=\Pi_{s_j}\)。由 [PIN (P8)–(P9)](../small-bridge77/PIN.md) 和 (Q3)，
\[
 \begin{split}
 \|x_j\|_p&\lesssim h^{-\nu/2},\qquad
       \|C_j x_j\|_p+\|\Delta g_j\|_p\lesssim1,\\
 \|(I-\Pi_j)x_j\|_p&\lesssim h^{-b_0}\qquad (d(s_j)\ge h^{b_0}),\\
 h\sum_{j=1}^n\mathbb E|\Delta x_j|^2
 &=h\sum_{j=1}^n\mathbb E(|\Delta y_j|^2+|\Delta w_j|^2)
                     +O_*(h^{2-\nu})\lesssim 1 .
 \end{split}                                                       \tag{B3}
\]
最后一步用 \(g_j\) 全程在同一个 \((\operatorname{im}J)^\perp\) 中，故其差分也与 \(J\Delta w_j\) 正交。另有
\[
 h\sum_j\mathbb E\big[(|x_j|+|x_{j-1}|)^2|\Delta x_j|^2\big]
                                   \lesssim h^{-\nu}.               \tag{B4}
\]
确实，\(\sup_j|w_j|\lesssim h^{-1/3}\)，含 \(|\Delta g|^2\) 的项直接用其四阶矩。对 \(|\Delta w|^2\)，含 \(g\) 的因子用独立性取二阶矩，其余用确定上界，再用 (Q3) 求和。全程同时反号仍保持联合律。

## 2　修正和真实磁价

按 [第 77 轮 (K4)–(K5)](../small-bridge77/KERNEL.md)，在整段左端停驻时令
\(r_j=h^{-1}(1-j/q)c,\ 0\le j\le q\)，并在 \(r_0\) 加 \(v/h\)。右端对称，其他时刻置零。子段先取准确端点，令 \(r_j=0\)。于是内部 \(C_j r_j=0\)，有
\[
 |r_j|\lesssim h^{-1/3},\qquad
             h\sum_j|\Delta r_j|^2\lesssim h^{5/6}.
\]
以 (G5) 的剪切置
\[
 b_j=D_{s_j}(x_j,x_j),\qquad z_j=x_j+r_j+h b_j,\qquad
                       X_j=\exp(h z_j)\Gamma_j .
\]
截断域内 \(|x_j|\lesssim h^{-2/5}\)，\(h^2|b_j|\lesssim h\)，故指数图单射。由 (G5) 与 (B3)，
\(\|b_j\|_p\lesssim h^{-b_0-\nu},\
  \|z_j\|_p\lesssim h^{-\nu/2}\)。
线性换标架和剪切的绝对 Jacobian 为一。按 [TRANSFER (1006)](../small-flat71/TRANSFER.md)，内部 Haar 体积与每步电归一相除，在 (B2) 的参考前因子之外额外给出的下界为
\[
 (j_G h^{\dim\mathfrak g})^{-3V}
 \exp\!\left[-C n Vh^2-C h^2\sum_{j=1}^{n-1}|z_j|^2\right].
\]
\(j_G\) 是单群原点处概率 Haar 密度，前因子可丢。后面的平均负对数乘 \(h\) 至多 \(O_*(h^{2-\nu})\)。

在开启区 \(d(s_j)\ge h^{b_0}\) 略去 \(j\)，此处 \(r=0\)。用 (G5) 及三阶 Taylor 界，
\[
 \begin{split}
 \mathcal F_s(hz)/h
    &= C_s x+hK(w)+D_2+\mathcal R,\\
 D_2&=\tfrac h2\{H_s[x,x]-H_s[\Pi_s x,\Pi_s x]\},\\
 \|D_2\|_2&\lesssim h^{1-\nu/2-b_0},\qquad
           \|\mathcal R\|_2\lesssim h^{2-b_0-3\nu/2}.
 \end{split}                                                       \tag{B5}
\]
第一项估计因为 \(D_2\) 每项都含一个 \((I-\Pi_s)x\)。余项用
\(|\mathcal R|\lesssim h^{2-b_0}|x|^3\)，由 \(|D_s(x,x)|\lesssim h^{-b_0}|x|^2\) 与 \(h^{1-b_0}|x|=o(1)\) 得出。

与 \(C_s x\) 的二次配对均值为零，且 \(K(w)\) 与其逐点正交。
\(h\|K(w)\|_2\lesssim h^{1-\nu}\)，故 \(hK(w)\) 与 \(D_2\) 的交叉项至多 \(O_*(h^{2-b_0-3\nu/2})\)。提取 \(h^2|K(w)|^2/2=\kappa Q(u)\)，使用 \(S(X_j)=|\mathcal F_s(hz)|^2/2\) 得
\[
 \mathbb E\!\left[\frac{S(X_j)}{h^2}
          -\frac{|C_j x_j|^2}{2}-\kappa Q(u_j)\right]
           \lesssim h^{2-\nu-2b_0}+h^{2-b_0-3\nu/2}
                        =h^{9/10}+h^{3/4}.                           \tag{B6}
\]

在关闭区可丢去参考中的非负四次价。无 \(r\) 时，二次项与 \(C_j x_j\) 的配对仍是奇次，平均损失至多
\(O_*(h^{2-2\nu}+h^{2-3\nu/2})\)。由 (G2) 的端点下界，关闭区对应时长至多 \(O_*(h^{b_0/2})\)。停驻段若 \(r\ne0\)，直接用 \(C_j r_j=0\) 和 \(\|\mathcal F_s(hz)/h-C_jx_j\|_2\lesssim h^{1-\nu}\)，乘回时长 \(O(h^{1/2})\)。最外端点磁半价在速率中各至多 \(O_*(h)\)，因为 \(|\mathcal F_s(c+v)|\lesssim |v|+|c+v|^2\lesssim h\)。故
\[
 \frac1h\!\left[\tfrac12(S(X_0)+S(X_n))+
                   \sum_{j=1}^{n-1}\mathbb E S(X_j)\right]
 \le h\sum_{j=1}^{n-1}\mathbb E\!\left[\tfrac12|C_jx_j|^2+\kappa Q(u_j)\right]
                                  +O_*(h^{7/10}).                    \tag{B7}
\]

## 3　电步与非阿贝尔常模

当相邻两点均开启时，由 (G5)
\[
 |\Delta b_j|\lesssim h^{-b_0}(|x_j|+|x_{j-1}|)|\Delta x_j|
                       + h^{1-4b_0}|x_{j-1}|^2.
\]
开关相邻至多两次，此时只用 \(\|b_j\|_2\lesssim h^{-b_0-\nu}\)。由 (B3)–(B4) 可得
\[
 h\sum_j h^2\mathbb E|\Delta b_j|^2
   \lesssim h^{2-2b_0-\nu}+h^{4-8b_0-2\nu}+h^{3-2b_0-2\nu}
   =h^{9/10}+h+h^{6/5}.
\]
\(\Delta x_j\) 与 \(\Delta b_j,\Delta r_j\) 的配对均值为零，且后两项不同时活动。故
\[
 h\sum_j\mathbb E|\Delta z_j|^2
    \le h\sum_j\mathbb E(|\Delta y_j|^2+|\Delta w_j|^2)+O_*(h^{5/6}).
                                                                    \tag{B8}
\]

取 \(c_j=h^{-1}(\Gamma_j-\Gamma_{j-1})\Gamma_{j-1}^*\)，
\(U_j=\exp(hz_j)\)。逐边精确恒等式给出
\[
 |X_j-X_{j-1}|^2/h^2
    =|c_j|^2+|U_j-U_{j-1}|^2/h^2+
                  2\langle c_j,(I-U_j^*U_{j-1})/h\rangle .
\]
第二项不超过 \(|\Delta z_j|^2\)。末项只需在移动步上估计，此时 \(r_j=r_{j-1}=0\)。由 (B3) 及矩阵乘积展开，
\[
 (I-U_j^*U_{j-1})/h
   =\Delta z_j-\tfrac h2(\Delta z_j)^2+\tfrac h2[z_j,z_{j-1}]
                                   +\mathcal R_j,
 \qquad \mathbb E|\mathcal R_j|\lesssim h^{2-3\nu/2}.
\]
第一项均值为 \(h\mathbb E\Delta b_j\)。用 \(c_j\) 的总变差界 [PIN (P2)](../small-bridge77/PIN.md) 分部求和，乘回 \(h\) 的总费用为 \(O_*(h^{2-b_0-\nu})\)。第二项只需 (B8) 的时间和，费用 \(O_*(h)\)。

第三项的关键是
\[
             \langle c_j,[Jw_j,Jw_{j-1}]\rangle=0                    \tag{B9}
\]
逐点成立。每个 \(c_j\) 的矩阵及其伴随均与 \(\mathfrak k\) 对易，对迹作循环移位即可。\(g\) 与 \(Jw\) 的交换子均值为零，由独立性与零均值给出。剩下的 \(\mathbb E[g_j,g_{j-1}]\) 用 Gaussian 坐标跨时对角性和标架速度，如 [PIN (P9)](../small-bridge77/PIN.md) 至多为 \(O_*(h^{1-\nu})\)。\(x,b\) 的混合项在全程反号下为奇次，\(b,b\) 的项用二阶矩。因此第三项在和 \(c_j\) 配对取均值后每步只需 \(O_*(h^{2-\nu}+h^{3-2b_0-2\nu})\)。这避免了要求四次势桥逐模有独立反号对称。由此
\[
 \frac1{2h}\sum_{j=1}^n\mathbb E|X_j-X_{j-1}|^2
 \le \frac h2\sum_{j=1}^n(|c_j|^2+
       \mathbb E(|\Delta y_j|^2+|\Delta w_j|^2))+O_*(h^{5/6}).         \tag{B10}
\]

## 4　收回核积分

限制内部真场积分到上述单射图像，用参考概率律乘除一次，对余下比的对数用 Jensen 下界。(B7)、(B10) 中的随机作用全部由对应参考价支付。额外的 \(\delta^2 |y_j|^2/2\) 为非负参考价，可丢去。由 (B2)
\[
 -h\log(B_h^n(X,Y)/\Lambda^n)
    \le nh\kappa E_{\mathfrak k}
      +h\sum_{j=1}^{n-1}W(s_j)+\frac h2\sum_{j=1}^n|c_j|^2
      +O_*(h^{7/10}).
\]
由 (G2) 的定时和 [PIN (P2)](../small-bridge77/PIN.md)，中间两项之和至多 \(S_{\rm seg}+O_*(h)\)。
\(nh=T_{\rm seg}+O(h^{1/2})\)，故首项换成 \(\kappa E_{\mathfrak k}T_{\rm seg}\) 的代价为 \(O_*(h^{7/6})\)。

最后处理任意子段的 \(h\) 端点扰动。即使只用 (Q3) 的确定上界，贴近两钉点的内部 \(\|x_j\|_2\) 也至多 \(O_*(h^{-1/3})\)。若直接乘电弦的一阶矩，这个粗界不够。改用原电平方的精确差。固定其中一个外端 \(X_0=\Gamma_0\)，改为 \(\Gamma_0+p\)，\(|p|\le h\)。在同一参考积分中，平均增加的电价乘 \(h\) 恰为
\[
         \frac{|p|^2}{2h}+
          \frac{\langle p,\Gamma_0-\mathbb E X_1\rangle}{h}.
\]
子段无漂移，\(\mathbb E x_1=0\)，故
\[
 |\mathbb E X_1-\Gamma_1|
    \lesssim h^2(\|\mathbb E b_1\|+\mathbb E|z_1|^2)
    \lesssim h^{2-b_0-\nu}+h^{2-\nu}.
\]
而 \(|\Gamma_1-\Gamma_0|\lesssim h\)，于是平均增费 \(O_*(h)\)。右端一样，只有一步时两端扰动共同用确定弦距界即可。新外端磁半价仍为 \(O_*(h)\)。这就证明了 (B1) 的两种形式。

