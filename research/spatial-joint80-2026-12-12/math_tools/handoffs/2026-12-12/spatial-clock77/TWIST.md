# 同群配平面作用的带电格隙之比

这里用正的扭转路径积分比较**分裂本身**。只保留 \(\log\Delta\) 的有限多个发散项通常不能给出此比较。证明适用于有非平凡中心的任意紧连通群，李代数非阿贝尔简单。全程保留真正的时间 Gauss 投影 \(\Pi\)。

## 1　结论与限序

固定同一群 \(G\) 上的两个忠实酉表示。用归一实迹，令
\[
 p_j(g)=c_j(1-\operatorname{ReTr}\rho_j(g)/\dim\rho_j),
      \qquad j=1,2,\qquad c_1=1 .
\]
选固定 \(c_2>0\) 使两个 Hessian 在单位元处相等。此处的 \(\dim\rho_j\) 是复表示维数。用该共同度量，\(h\to0\) 时两个 Wilson 参数分别为 \(c_j/h^2\)。假设
\[
 4\le L_i\le C_0 h^{-1/50},\qquad V=\prod_i L_i,\qquad
              p_2-p_1=O(\operatorname{dist}(g,1)^{2r}),\quad r\ge2
                                                                  \tag{9}
\]
其中 \(r\) 为固定整数。\(r=2\) 自动满足，因两价在取逆下对称。
所有 \(O\) 常数允许依赖这两份固定表示、\(C_0\) 及 \(r\)。记
\(\delta_{\chi,j}=-\log(\lambda_{\chi,j}/\lambda_{0,j})\)
为同一非平凡中心特征的真空以上能量，以格步为单位。那么
\[
 \boxed{\displaystyle
   \left|\log\frac{\delta_{\chi,2}}{\delta_{\chi,1}}\right|
                  \le C h^{53r/50-2} .}                           \tag{10}
\]
特别对任意这样的两份表示，真分裂之比为 \(1+O(h^{3/25})\)。不要求两种作用量相差很小的常数。不能用本式比较不同中心商的特征标。

第 71 和 76 轮的尺寸界若在端点上带固定乘数 \(C_0\)，证明仍适用。具体用到的估计为 [第 71 轮 (19)](../spatial-well71/SPECTRUM.md) 的第二支分离、[LONG (15)](../spatial-flux76/LONG.md) 及 [CENTRE (C1)](../small-bridge76/CENTRE.md)。各处有关尺寸的消项都有严格的幂次裕量，常数可随 \(C_0\)。也可只取上式中 \(C_0\le\min(1,c_2^{1/100})\) 直接应用原文。对第二表示，原小参数为 \(h/\sqrt{c_2}\)，未乘 \(c_2\) 的度量中单轴长度相应除以 \(\sqrt{c_2}\)。伴随频率取决于群元，与此度量倍数无关。故在共同参数上两份首作用都是同一个 \(S=S_{\chi,L}\)，且
\[
 c/L\le S\le C L^2,\qquad
               |h\log\delta_{\chi,j}+S|\le C h^{3/50}.             \tag{11}
\]
同轴的首值分裂对同一中心商及同一空间尺寸比较。

## 2　扭转路径没有符号抵消

暂对一份作用省略 \(j\)。记 \(B\) 为按 [TRANSFER (1002)](../small-flat71/TRANSFER.md)
归一的全边一步。它含标量 \(z^{-3V}\)，
\(z=\int e^{-p(g)/h^2}\,dg\)。令 \({\cal Z}=Z(G)^3\)，
\(U_\xi\) 为实际中心缝的作用，\(P_\chi\) 为该特征的正交投影。定义
\[
 \begin{split}
 n&=\lceil h^{-7/4}\rceil,\qquad
 {\cal W}_0=P_{\bf 1},\\
 {\cal W}_\chi&=P_{\bf 1}-(P_\chi+P_{\bar\chi})/2
     =\frac1{|{\cal Z}|}\sum_{\xi\in{\cal Z}}
                  (1-\operatorname{Re}\chi(\xi))U_\xi,\qquad \chi\ne1,\\
 Z_\gamma(B)&=\operatorname{Tr}({\cal W}_\gamma \Pi B^n),
                   \qquad \gamma\in\{0,\chi\}.
 \end{split}                                                       \tag{12}
\]
两种积分都有同一个正的原路径表示，只改变最后中心缝的非负权。特别 \({\cal W}_\chi\) 并非正算子，**非负性用于路径密度**。从第一片依次作 \(n\) 次真转移，末片是第一片的任意顶点规变再乘相应的中心缝。规变和符号都积分，不能直接令末片等于第一片。

每扇区第二值与 \(\lambda_0\) 的相对距离至少 \(c\kappa\)，\(\kappa=h^{2/3}V^{-1/3}\)。以二步 Hilbert–Schmidt 迹控制余项，有
\[
 \frac{Z_0(B)}{\lambda_0^n}=1+O(e^{-c n\kappa}),\qquad
 \frac{Z_\chi(B)}{\lambda_0^n}=1-e^{-n\delta_\chi}+O(e^{-c n\kappa}).
                                                                    \tag{13}
\]
用到 \(\lambda_0\ge e^{-CV}\)，二步归一迹至多 \(e^{C V(1+|\log h|)}\)，以及实核下共轭扇区等谱。因
\(n\kappa\ge c h^{-319/300}\)，而 \(S/h\le C h^{-26/25}\)，前者快于后者。
又 \(S/h\ge c h^{-49/50}\)，故 \(Z_\chi/Z_0=n\delta_\chi(1+O_M(h^M))\) 对任意固定 \(M\) 成立。所需时间是格上的多项式。

## 3　对大步作正的路径倾斜

令 \(W(X,Y)\) 是此步完整电价加两端各半磁价的和，除以 \(h^2\)。故 \(B=z^{-3V}e^{-W}\)。取
\[
   R=C_1 V(1+|\log h|),\qquad
   B^+(X,Y)=B(X,Y)\exp\{\theta W(X,Y)1_{W(X,Y)>R}\}
                                                               \tag{14}
\]
其中 \(\theta=1/8\)。下文可把 \(>\) 换成相同的可测端点约定。
\(B^+\) 是有界、自伴、严格正核且仍与所有规变、中心作用对易。没有假设其谱非负。对
[LONG §2](../spatial-flux76/LONG.md) 的每一份权 \(\phi\)（包括零），
\[
      \|e^{\phi/h}(B^+-B)e^{-\phi/h}\|\le e^{C V-R/4}.              \tag{15}
\]
确实，\(\|\nabla\phi\|^2\le CV\)，而测地距离平方至多为电弦价的固定倍数。故 \(|\phi(X)-\phi(Y)|/h\le W/8+CV\)。在大步上另取 \(W/4\) 付 \(R/4\)，剩下至少 \(W/2\)，电半价行和至多 \(e^{CV}\)。反向同理。选定充分大的 \(C_1\) 后，(15) 除以 \(\lambda_0\) 仍可小于任意**事先指定的**固定幂，这里 \(h^{10}\) 已足够。

记 \(\lambda_0^+,\lambda_\chi^+\) 为新首值。严格正核的首态 \(\psi^+\) 仍正且物理。
每个扇区的第二条及以下**按绝对值**仍至多为 \(\lambda_0^+(1-c\kappa)\)。对正值用极小极大及 (15)，对负值用 \(B\ge0\) 及零权算子差。相同范数的代价不影响 (13) 的余项估计，因 \(B^+\) 的二步迹仍至多 \(e^{CV(1+|\log h|)}\)。且 \((\lambda_0^+/\lambda_0)^n=1+O(nh^{10})\)。

现在只需 \(B^+\) 的**分裂上端**。其相对误差阶不由零权扰动界单独推出。对每轴用原来的 \(\phi\)，置 \(F=e^{\phi/h}\psi^+\)。有
\[
  \langle F,e^{\phi/h}B e^{-\phi/h}F\rangle
             =(\lambda_0^++O(h^{10}\lambda_0))\|F\|^2 .
\]
左边是正积分，故 [BARRIER §3](../spatial-flux76/BARRIER.md) 的 Jensen 分块以原 \(B\) 原样使用。
双侧分块的局部范数及活跃区余量全用 [LONG §3](../spatial-flux76/LONG.md)，误差 \(O(h^{53/200}\Lambda)\)，活跃损失至少 \(c h^{13/50}\Lambda\)，两者之间容得下 (15)。得 \(\|F\|^2\le2\)。
原中心井质量也成立。例如由 (15) 在平凡扇区的真空间隔得
\(\|\psi^+-\psi\|\le C h^{10}/\kappa\)，只在断相位试向量的普通归一处使用，不用来估计变号费用。
在相位改变的好对上用同一两份加权质量与 \(\|B^+\|=\lambda_0^+\)。
真实大面、大步尾虽增加了因子 \(e^{\theta W}\)，余价仍给 \(\exp(CV-c h^{-4/3})\)。首态 Dirichlet 恒等式对正核照常成立，故
\[
        0\le 1-\lambda_\chi^+/\lambda_0^+
                 \le \exp(-S/h+C h^{-47/50}).                     \tag{16}
\]
(13) 对 \(B^+\) 仅以上端使用，不以新分裂下端作分母。

对 (12) 各自的真正路径概率 \(\mathbb P_{\gamma}\)（用 \(B\) 的积分归一），置
\(D=\sum_{\ell=1}^n W_\ell1_{W_\ell>R}\)。在最后一跳中真实地保留规变和中心扭转。由 (11)–(16)，
\[
 \begin{split}
 \log\mathbb E_\gamma e^{\theta D}
         &=\log(Z_\gamma(B^+)/Z_\gamma(B))\le C h^{-47/50},\\
 \mathbb E_\gamma D^r&\le C_r h^{-47r/50},\\
 \mathbb E_\gamma\sum_\ell W_\ell^r
         &\le n R^r+C_r h^{-47r/50}.
 \end{split}                                                       \tag{17}
\]
第二行可在 \(D>2Ch^{-47/50}/\theta\) 用指数尾积分。最后一行对所有坏步只付一次总幂，**不乘 \(n\)**。对固定 \(r\ge2\)，\(7/4+3r/50<47r/50\)，故连同对数也有 \(nR^r=O_r(h^{-47r/50})\)。

## 4　换作用和数据处理

两个未除电归一的 \(n\) 步积分记为 \(\widehat Z_{\gamma,j}=z_j^{3V n}Z_\gamma(B_j)\)，
对应总价格之差记为
\(D_{21}=\sum_{\ell}(W_{\ell,2}-W_{\ell,1})\)。
由共同的 Haar、扭转和规变基准，(9) 与固定忠实表示的全局距离比较给
\[
     |D_{21}|\le C h^{2r-2}\sum_\ell W_{\ell,j}^r
                           \qquad\text{对 }j=1,2 .
\]
真面每份计一次，端半价只增加固定常数。用两侧各自的 (17)，得
\[
 -\mathbb E_{\gamma,1}D_{21}
 \ \le\log(\widehat Z_{\gamma,2}/\widehat Z_{\gamma,1})
 \ \le-\mathbb E_{\gamma,2}D_{21},\qquad
 \mathbb E_{\gamma,j}|D_{21}|\le C h^{53r/50-2}.                     \tag{18}
\]
两个方向的 Jensen 不等式避免对有符号换权因子估绝对指数矩。
从 \(\chi\) 的式子扣零标号式子，电归一消去，(13) 即给 (10)。
同理 \(1-\lambda_\chi/\lambda_0\) 的比有相同界。因有限特征表上一致，取最小分裂也成立。

另有联合路径律的全变差比较。设 \(p,q\) 是同标号 \(\gamma\) 两份**归一**路径密度。则
\(\int_{p>q}(p-q)\le\int p|\log(p/q)|\le C h^{53r/50-2}\)。
所有共同可测读数均继承此界，包括使用相同条件随机机制后的数据。这里的路径长度是 (12) 的 \(n\)，不能拿来比较超长圆或按两份不同后验选取的事件。

