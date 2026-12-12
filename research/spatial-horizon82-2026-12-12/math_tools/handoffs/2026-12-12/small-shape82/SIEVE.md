# 格绕数中非本原项的统一上限

本页只用原格标量频率。用 [WINDING (1548)](WINDING.md) 的系数
\(a_{Lb}=-\widehat\Omega((L_i b_i)_i)>0\)。设
\[
      A_L=\sum_{b\in\mathbb Z^3\setminus\{0\}}a_{Lb},\qquad
    \mathcal P=\{b\in\mathbb Z^3:\gcd(|b_1|,|b_2|,|b_3|)=1\}.
\]
对任意 \(L_i\ge4\)，无长宽比条件，成立
\[
 \boxed{\qquad
 \sum_{b\ne0,\ b\notin\mathcal P}a_{Lb}<\frac{19}{200}A_L,\qquad
             A_L\ge c\,m^{-4}\quad(m=\min_i L_i).
 \qquad}                                                           \tag{1602}
\]
第二式只保留最短轴的一次绕数。第一式通过以下膨胀估计得到
\[
       A_{qL}\le q^{-4}A_L
      \begin{cases}
           1.15,&q=2,\\
           1.37,&q\ge3,\quad q\text{ 为整数}.
      \end{cases}                                                    \tag{1603}
\]
常数是有理上界。单独的每个 Fourier 系数无需随尺度比满足完全齐次关系。

## 1　按第一根非零轴消去一维

把 \(A_L\) 按 \(b\) 的第一根非零轴 \(i\) 和其非零整数值 \(n=b_i\) 分组。其它轴中 \(j<i\) 要求 \(b_j=0\)，\(j>i\) 任意。记 \(D=L_i|n|\ge4\)。给定其它两份角 \(p_j\) 和一份辅助连续角 \(p_0\)，把三元向量统记成 \(p\)。用 [SPECTRAL §1](../small-flat71/SPECTRAL.md) 的对数表示，沿 \(i\) 轴取非零 Fourier 系数得到该组的总和
\[
    \frac1D\int d\mu_L(p)\, e^{-D\Omega(p)},\qquad
    d\mu_L=\frac{dp_0}{2\pi}
       \prod_{j<i}\frac{dp_j}{2\pi}
       \prod_{j>i}\left(\frac1{L_j}\sum_{k_j=0}^{L_j-1}
                            \delta_{2\pi k_j/L_j}(dp_j)\right).
                                                                    \tag{1604}
\]
所有角均取 \([-\pi,\pi)\) 代表。确实对余方向频率平方和
\(s=\sum_{a=1}^3(2-2\cos p_a)\)，有
\[
 \log(s+2-2\cos\theta)
    =\omega(s)+\log|1-e^{-\omega(s)}e^{\mathrm i\theta}|^2.
\]
右侧的非零 \(D\) 次系数正是 \(-e^{-D\omega(s)}/D\)，与 \(\theta\) 无关的对数归一项消失。\(s=0\) 可按可积对数极限读取。再对 \(j>i\) 的全部绕数求和就是网格平均，\(j<i\) 的零绕数则用连续角平均。也可先在后三角的有限网格和连续角上平均后，利用 (1548) 绝对收敛取系数，避开单点的 Fourier 级数问题。

## 2　把新网格拆回原网格

将各 \(L_i\) 同时乘整数 \(q\)。在 (1604) 的新组中，改变量 \(p'=(p+2\pi k)/q\)，其中
\[
       k\in\mathbb Z^3,\qquad -q\pi\le p_j+2\pi k_j<q\pi
                            \quad\text{逐坐标}.
\]
对连续角是分段换元，对离散角是将 \(qL_j\) 份节点精确拆成每个原节点的 \(q\) 份逆像。故同一组的总和变为
\[
       \frac{q^{-4}}{D}\int d\mu_L(p)
                       \sum_k e^{-D q\Omega((p+2\pi k)/q)} .
                                                                    \tag{1605}
\]
下文逐 \(p\) 比较内和与 \(e^{-D\Omega(p)}\)。当 \(k=0\)，由
\(q\sin(t/q)\ge\sin t\) 对 \(0\le t\le\pi/2\) 及
\(q\operatorname{arsinh}(t/q)\ge\operatorname{arsinh}t\)
知这一份至多为原值。

## 3　离原格最近的额外像

对 \(|k|_\infty=1\)，设 \(j\in\{1,2,3\}\) 为非零坐标数，\(s\) 为未移位坐标的 \(\sum\sin^2(p_a/2)\)，故 \(0\le s\le3-j\)。每个移位坐标满足
\(q\sin(|p_a+2\pi k_a|/(2q))\ge q\sin(\pi/(2q))\ge\sqrt2\)。
因此
\[
 \begin{split}
 q\Omega((p+2\pi k)/q)-\Omega(p)
   &\ge F_j(s):=4\operatorname{arsinh}(\sqrt{s+2j}/2)
                              -2\operatorname{arsinh}\sqrt{s+j},\\
 \sup_{0\le s\le3-j}e^{-4F_j(s)}
   &<\begin{cases}
            .037,&j=1,\\ .009,&j=2,\\ .003,&j=3.
        \end{cases}
 \end{split}                                                       \tag{1606}
\]
第一行还用了 \(q\operatorname{arsinh}(t/q)\) 随 \(q\) 递增。为核数字，\(F'_j\) 的符号是
\(3s^2+4js-4j\) 的符号。最小点依次为 \(2/3,\ (2\sqrt{10}-4)/3,\ 0\)。把这些点代入
\[
        e^{-4F_j(s)}=
          \frac{(\sqrt{s+j+1}+\sqrt{s+j})^8}
           {((\sqrt{s+2j+4}+\sqrt{s+2j})/2)^{16}}
\]
即可，附 [check.py](check.py) 的整数平方根包围。由 \(D\ge4\)，同一表控制各个额外像与原值之比。

当 \(q=2\)，每个原坐标只有一份额外逆像，故三种数量依次为 \(3,3,1\)，上述上端的和为 \(.141<.15\)。对 \(q\ge3\)，三种数量至多 \(6,12,8\)，和至多 \(.354\)。

## 4　其余像与整除并集

若 \(|k|_\infty=j\ge2\)，至少有一坐标位移后模长不小于 \((2j-1)\pi\)，且 \(q\ge2j-1\)。按
\(q\sin((2j-1)\pi/(2q))\ge 2j-1\)，得到
\[
       q\Omega((p+2\pi k)/q)-\Omega(p)
        \ge 2(2j-1)\operatorname{arsinh}(1)
                                 -2\operatorname{arsinh}\sqrt3 .
\]
故这一批的总比值至多
\[
   \sum_{j\ge2}(24j^2+2)\frac{(2+\sqrt3)^8}
                                  {(1+\sqrt2)^{8(2j-1)}}
       \le \frac{98\cdot4^8(5/12)^{24}}
                      {1-3(5/12)^{16}}<.006.                      \tag{1607}
\]
这里每壳点数为相邻两个整立方之差。于是 (1605) 逐组给 (1603)。

每个非本原非零 \(b\) 的坐标公因数含某个素因子，故其总权不超过 \(\sum_{q\ {\rm prime}} A_{qL}\)。对五及以上的素数放宽为所有整数，得到总量与 \(A_L\) 之比至多
\[
    \frac{1.15}{16}
       +1.37\left(\frac1{81}+\frac1{625}+\frac1{375}\right)
               <.095.
\]
末项用 \(\int_5^\infty t^{-4}\,dt\)，证毕。
