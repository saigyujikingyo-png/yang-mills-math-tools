# 第 102 轮　同一个空间的两只圆

**结论是条件定理。** 采用[第 100 轮原表及逐相回传](../physical-roofaudit100/BRIDGE.md)的全部纸面前提。一列判别实验只需一种空间、每尺度一份对径两片。得到了新的压强下界和曲率控制。尚未证明指定四维原 Wilson 律通过这项冷端检验，未得无条件质量隙。

## 1　判据

取任意固定 \(u_0>0,\ u_n=2^nu_0\)。在同一原裸格上按同一个偶格底长 \(l\) 逼近 \(u_n\)，空间为
\[
             (4l,8l,32l),
 \qquad\text{时间圆为 }l\text{ 或 }32l .
\]
取一枚公平位，位零时每个尺度独立取短圆的完整对径两片，位一时每个尺度独立取长圆的完整对径两片。保留全部 Gauss 谱与中心扇区。用前 \(N\) 个尺度判别此共同位，\(p_N\) 为最优错误率，\(\bar p_N\) 表示先固定 \(N\) 后沿原两层提取的上极限。则
\[
 \boxed{\displaystyle
 \limsup_{N\to\infty}
       \left(\frac N{\log N}\right)^{45/256} 2\bar p_N=\infty
 \quad\Longrightarrow\quad
       \inf_{\xi}\Delta_\xi>0 .}                                      \tag{1}
\]
在相应原盒列上还得到每个 \(C_0>0\) 各有 \(\delta>0\) 使
\(\log K(C_0\log R+o(\log R);R^3)=O(R^{3-\delta})\)。原相的命题依赖[上述 BRIDGE](../physical-roofaudit100/BRIDGE.md)中严格有限初值向指定相的传递。不能用一只有限盒的数值代替 (1) 的无界前缀。

记两只圆的对径两片概率为 \(\mu_n,\nu_n\)，在原限序上取
\(J_n=-\log\operatorname{Aff}(\mu_n,\nu_n)\) 的极限。更宽的充分条件是
\[
 \liminf_N\left[
      \frac{256}{45}\sum_{n<N}J_n-\log N+\log\log N\right]=-\infty .    \tag{2}
\]
因为 \(2p_N=\int\min(d\bigotimes\mu_n,d\bigotimes\nu_n)\le e^{-\sum J_n}\)，在有限格用此式后再取固定前缀极限即得 (1)。[第 101 轮的真实条件积分](../physical-cold101/EIGHT.md) 可直接代入，现在每个尺度仅有一份记录。压强证书另用未观测的辅助盒，证书中的最大有限边为 \(64u_n\)。本结论减少形状数和记录份数，未保证单只盒更小或数值收敛更快。

## 2　一只短圆也有等价的读法

在固定有限格上，用普通空间片的积 Haar 作为基准。记
\[
 A(x,y)=\sqrt{d\mu_n/(dx\,dy)}
       =T^{l/2}(x,y)/\sqrt{\operatorname{Tr}T^l},
 \qquad D(x,y)=\frac{A^{32}(x,y)}{A(x,y)} .
\]
开根逐点做，整数幂按核复合做。普通 Wilson 核处处正，\(A\) 对称，\(\operatorname{Tr}A^2=1\)。可在分子分母一同使用未归一的开带振幅，这只把 \(D\) 乘以一个正常数。于是
\[
 E_{\mu_n}D=\operatorname{Tr}A^{33},\qquad
 E_{\mu_n}D^2=\operatorname{Tr}A^{64},\qquad
 2J_n^{\rm raw}
   =\log\frac{E_{\mu_n}D^2}{(E_{\mu_n}D)^2}
   =\log\left(1+\frac{\operatorname{Var}_{\mu_n}D}{(E_{\mu_n}D)^2}\right).
                                                                    \tag{3}
\]
这是由于 \(A^{32}/\sqrt{\operatorname{Tr}A^{64}}\) 是长圆密度的逐点开根。故 (2) 中可以直接把 \(2J_n\) 换成 (3) 的原限序值。这里唯一输入是同一个短圆的两片密度，也可以读其任意整体正倍数。仍需计算长为 32 的核幂及相对二阶矩，未知的体积常数消掉了，数据误差并未消掉。不能拿一次随机路径的乘积代替已经积分的 \(D\) 去断言等式。

## 3　消去体积项和没有测量的盒

以一只截面 \(s=(4,8,32)\) 为单位，令 \(z(r)=\log Z(ru_n,su_n)\)，\(Z\) 只减同一全无限体积压强。在有限格上 \(z\) 也可直接用原配分。设
\[
 \begin{split}
 c_j &= 2z(2^j)-3z(2^{j+1})+z(2^{j+2}),\\
 A_n &= \tfrac1{45}c_0+\tfrac{43}{35}c_1+
                \tfrac{29}{15}c_2+\tfrac83c_3,\qquad H_N=\sum_{n<N}A_n .
 \end{split}                                                       \tag{4}
\]
各项消去仿射部分，故在此截面单独扣真空也可以。\(J_n\) 恰为
\(\tfrac12[z(1)+z(32)]-z(33/2)\)，这是 [第 101 轮 (43)](../physical-cold101/EIGHT.md) 的原核恒等式。对凸函数以折线 \((r-b)_+\) 检验，\(A_n,J_n\) 的核都分段线性，端点同时为零。按结点 \(2,4,8,16,33/2\)，两核之比为
\[
 \tfrac4{45},\quad \tfrac{344}{105},\quad \tfrac{464}{105},
              \quad \tfrac{256}{45},\quad \tfrac{16}3 .
\]
故 \((4/45)J_n\le A_n\le(256/45)J_n\)。常数 \(256/45\) 对这两个泛函及任意凸函数达到了上限。这个最优性只关于 (4) 的中点弦比较。

[有限证书和整数证明](PROOF.md) 说明在无严格有限初值时
\[
                 N\le C(1+H_N)e^{H_N}.                              \tag{5}
\]
因此 \(H_N\ge\log N-\log\log N-O(1)\)，得到 (2)。该证明将整个外推公式换成一个不对称的四维盒组合，利用各轴置换和相邻尺度共享的盒，最后只留下同一空间的四个 \(c_j\)。用多个空间时不能在带符号的盒组合中各扣各的真空。

[动力学与反向核查](TEST.md) 说明原两盒允许同一真空带上的共同更新，另给出原紧圆群的严格反向对照及 (3) 的小型有理检验。

[单形状的增长率](AREA.md) 证明对任意实数 \(u\to\infty\)，同一空间的 \(J(u)/u^2\) 渐近下界为 \(191A_\infty\)，上界为 \(533A_\infty\)。其中 \(A_\infty=\lim_{t\to\infty}t^2P(t,\infty^3)\)。因此仅一列低点就能排除面积项。这个比较在名义时长参数为任意多项式倍数的预解式更新下仍成立。

## 4　复算

在项目根目录运行

~~~sh
python3 -B math_tools/handoffs/2026-12-14/physical-affine102/check.py
~~~

只用 Python 3.10 以上标准库，无联网和写入。加 --full 可列出全部有理乘子与 \(Q\) 系数。固定的行号见 [check.py](check.py)，输出见 [CHECKS.txt](CHECKS.txt)。脚本重新解出证书，比较全部有理系数，检验结点比例和有限核。未复算原生产格、无穷极限和逐相接口，未作 Lean 形式化。上游原表、普通压强、核和整数外推的前提分别见各节链接。

