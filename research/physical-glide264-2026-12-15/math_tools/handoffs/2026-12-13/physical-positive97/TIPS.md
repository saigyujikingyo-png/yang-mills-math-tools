# 单一时距的两张空间片，允许连续共同变量

[折叠版本](FOLD.md) 的真时间宽度可以收至零，代价是多出一项。
下文给出完整费用，任意近似律只需按真概率有重叠。
这里 \(A=X_0,B=X_b\) 是同一普通原 \(R^4\) 圆的两张空间片，
\(P_b\) 为其联合律，\(\rho\) 为共同边缘。
\(b=C\log R+O(1)\) 与各格对齐。真实厚带的宽度 \(h\) 固定。
用 [FOLD](FOLD.md) 的原相、正窗、解析及先后极限输入。

**结论。** 若某个指定支撑相在 \((0,g)\) 有正谱，\(Cg\le 3/2\)，可选
\(\gamma<g,\ C\gamma<3/2\)，固定正常数 \(c,\epsilon_0\)，使任一
\(Q^0(J,A,B)\) 若 \({\rm TV}(Q^0_{AB},P_b)\le\epsilon_0\)，令
\(H=I_{Q^0}(J:A,B),\ d=I_{Q^0}(A:B\mid J)\)，则
\[
 \boxed{\quad H+1+\sqrt{R^3\big(1+d+H/R\big)}
                    \ \ge\ c R^3 e^{-\gamma b}.\quad}              \tag{12}
\]
对所有充分大盒、每盒全部充分深的指定细化成立。若 \(H,d\) 任一无限则直接成立。
没有要求标签的熵有限，也没有要求近似律有处处正的密度。

特别地，令 \(0\le\alpha,\delta<3\)，若在同一二重极限存在逼近使
\({\rm TV}\to0,\ H\le R^{\alpha+o(1)},\ d\le R^{\delta+o(1)}\)，则
\[
      \boxed{\quad
        \Delta_\xi\ge {1\over C}\min\{3-\alpha,\ (4-\alpha)/2,\
                                                     (3-\delta)/2\}
                  \quad\text{对每个指定支撑相。}\quad}             \tag{13}
\]
条件独立时可取 \(\delta=0\)。
若 \(H\) 由 \(\log r\) 支付，另有一份使用稀网近公平符号的证明，
见 [LIMIT (21)–(24)](../physical-block97/LIMIT.md)。
本页改用固定网距与任意连续 \(J\)，且 \(d\) 可随盒增长。
(13) 取反证明如 (11)。分段线性常数均为充分条件，未断言最优。

## 1　先控制两片的真信息分位数

令 \(D_b=\log(dP_b/d(\rho\otimes\rho))\)。
对 \(\tau>\log4\)，
\[
         P_b(D_b>\tau)
          \le3\epsilon_0+{H+d+\log2\over\tau-\log4}.                \tag{14}
\]
事实上在第一栏的坏集 \(dQ_A^0>2\,d\rho\) 上，
\(\rho\) 质量至多 \(\epsilon_0\)，可用两者之和为底。第二栏相同。
在余下两栏都好的矩形内，\(D_b>\tau\) 的事件在 \(Q_A^0\otimes Q_B^0\)
下质量至多 \(4e^{-\tau}\)。二元化相对熵给
\(Q^0_{AB}\) 在该事件的概率至多 \((I_{Q^0}(A:B)+\log2)/(\tau-\log4)\)。
由 \(I_{Q^0}(A:B)\le I_{Q^0}(A:B,J)\le H+d\) 并加一次总变差即得。
独立项没有乘上 \(e^\tau\) 倍的近似误差。

## 2　在真实长补弧选同一个好集

把左右带记为 \({\cal A},{\cal B}\)，含各自端片。\(K_A,K_B\) 分别为真场给本侧
端片后向外延伸 \(h\) 的条件核。记 \(\mathbb P\) 为真两带联合律，置
\[
        D_*=\log {d\mathbb P\over d(P_b K_AK_B)} .
\]
[BRIDGE (2)–(9)](../physical-block97/BRIDGE.md) 在真实路径上给
\[
 \mathbb P\{D_*>4u\}
   \le 2P_b(D_b>\tau)+2e^{-u}
       +{2\over u}\left({\tau+4\over 1+\lfloor(R-2b-2h)/h\rfloor}+2\right).
                                                                    \tag{15}
\]
这一式先按一个锚点望远镜累加信息密度，再把每个短段单独按桥方向移动。
对给定 \(h\)，(15) 在 \(R\) 大时只需 \(u=O(1+\tau/R)\) 即可使末两项任意小。
若先将所有层的稀有事件各按一次总变差支付，结果中会多一因子 \(R/h\)。

由 [WINDOW (W3)–(W4)](../physical-thick97/WINDOW.md) 取 \(h\) 足够大，
存在读数向量 \(X=X({\cal A}),Y=Y({\cal B})\)，
\(M\asymp R^3\)，满足 [REFINE (1)](REFINE.md) 且 \(K=2\)，
并有 \(\mathbb P(E)\ge p>0\)，\(E=\{X\cdot Y>M e^{-\gamma b}/4\}\)。
可取 \(\epsilon_0=p/100\)，
\(\tau=\log4+100(H+d+1)/p\)，\(u=(100/p)(1+(\tau+4)/(1+\lfloor(R-2b-2h)/h\rfloor))\)。
注意 \(P_b\{dP_b>2dQ^0_{AB}\}\le2\epsilon_0\)。
取
\[
         G=E\cap\{D_*\le4u\}\cap\{dP_b\le2dQ^0_{AB}\},
             \qquad \eta=\mathbb P(G)\ge p/2.                       \tag{16}
\]
三个条件在同一原场上判定。

## 3　补上标签后验，信息分成两笔

用 \(\mathbb P(\cdot\mid G)\) 和 \(Q^0(J\mid A,B)\) 画出联合律 \(Q\)。
它的 \(J\) 给定两片后不再读补带。
\[
    Q_{JAB}\le(2/\eta)Q^0,\qquad
    Q\le(2/\eta)e^{4u}\, Q^0 K_AK_B,\qquad
    Q_{XY}\le P_{XY}/\eta .                                        \tag{17}
\]
\(P_{XY}\) 表示真向量律。第一式中右侧没有 \(e^{4u}\)。
从 \(Q^0\) 按 \((\eta/2)dQ_{JAB}/dQ^0\) 接受后得到 \(Q_{JAB}\)。
同 [REFINE (6)](REFINE.md) 的接受位论证给
\[
     I_Q(J:X,Y)\le I_Q(J:A,B)
              \le(2/\eta)[H+h_2(\eta/2)] .
\]
所以 (5) 中的 \(B\) 至多是这个上端加 \(\log(1/\eta)\)。

令 \(\ell=\log[dQ^0/d(Q^0_J Q^0_{A|J}Q^0_{B|J})]\)。
在 \(Q^0\) 下 \(E\ell_+\le d+1/e\)，因为 \(r\log(1/r)\le1/e\)。
对以 \(J\) 为共同变量的乘积参考律，
\[
 \begin{split}
 I_Q(X:Y\mid J)
   &\le {\rm KL}\!\left(Q\ \middle\|\ Q^0_J Q^0_{A|J}K_A Q^0_{B|J}K_B\right)\\
   &\le 4u+\log(2/\eta)+(2/\eta)(d+1/e).
 \end{split}                                                       \tag{18}
\]
先取 (17) 第二项的对数，再对 \(\ell_+\) 用第一项。若 \(Q^0\) 给 \(J\) 后精确独立，
\(\ell=0\)，最后一项可直接去掉。
代 [REFINE (5)](REFINE.md) 的 \(\lambda=2\)，并用
\(E_QX\cdot Y\ge M e^{-\gamma b}/4\)，得到 (12)。

固定格的整片共享信息上端仍须对真实 Wilson 律给出。
这份必要量在 \(\alpha\ge2\) 时把第 95 轮
[有符号秩](../physical-order95/RANK.md) 的 \( (3-\alpha)/(2C)\)
提高到正生成的 \((3-\alpha)/C\)，两证明所用近似类不同。
[RESET](../physical-block97/RESET.md) 给出完整补带费用达到一阶的严格正链，
未排除仅为时间差源收费的更强两片结论。
