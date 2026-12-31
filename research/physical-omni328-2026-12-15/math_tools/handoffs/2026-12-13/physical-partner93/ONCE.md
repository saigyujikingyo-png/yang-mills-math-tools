# 每对只问一次是否换号

这里保留 [BIRTHDAY](BIRTHDAY.md) 的两张真端片。对每对只运行一次预定的条件平稳核，
读末编号是否与起始编号不同，记为 \(J_{ij}\)。仍允许各对共用未报真路径。

## 1　一次末号的总体上下端

给报告，真条件编号概率为 \(w,1-w\)。任何保条件律的核都有换号率
\(\le2\min(w,1-w)\le2\sqrt{w(1-w)}\)。给有序真端点的换号概率至多 \(\min(1,R_{ij})\)。
对两对共用原圆的情形，交集的条件概率至多为 \(\min(1,R_{ij},R_{ik})\le\sqrt{R_{ij}R_{ik}}\)。
于是 \(t=\mathbb EJ_{ij}\) 和 \(A_n=\{\sum J_{ij}>0\}\) 满足
\[
  \frac{1}{1+(M_n t)^{-1}+N_np_3/(M_n t)^2}\le\Pr(A_n)\le M_n t\le M_n p .
                                                                        \tag{44}
\]
无须预先知道混合时间。若在给定报告下完整重抽，记换号率为 \(t_*\)。
用 \(\mathbb E\,2w(1-w)\) 得 \(t_*\le p/2\)，任何核也有 \(t\le2t_*\)。

## 2　利用真实半步正性给反向估计

在同一空间盒以首根为一，\(S=e^{-sH/2}\)。先取有限原格，使 \(S\) 有非负连续核，
底测度记为 \(\lambda\)。要求此半步转移半正定，且在同一迹空间
\(K(s/2)=\operatorname{Tr}S\)。写
\[
       D(x)=S(x,x),\quad A(x,y)=\frac{S(x,y)}{\sqrt{D(x)D(y)}}\in[0,1],
       \qquad \Delta=\log\frac{K(s/2)}{K(2s)} .
\]
可直接用未作真空 Doob 变换的核。正对角几乎处处足够。
将两种端点布局开根相乘后归一，得到一张**普通倍圆**上的四张片
\[
 d\mathcal C=\frac{S(x,y)S(y,x')S(x',z)S(z,x)}
                   {K(2s)}\,d\lambda^4 .
\]
四条边有同一边缘。对其中一条有
\[
  \mathbb E_\mathcal C \frac1{A(x,y)}
    \le\frac{\langle\sqrt D,S^3\sqrt D\rangle}{K(2s)}
    \le\frac{\operatorname{Tr}S}{K(2s)}=e^\Delta .                    \tag{45}
\]
没有在分母中把倍圆换成两只独立的短圆。若核有零，积分只取正支撑。

给定 \(y,z\)，两张片 \(x,x'\) 在 \(\mathcal C\) 下条件独立同律。
令 \(v(x)=\log A(x,y)-\log A(x,z)\)。所有对角因子在两种布局的比中消去，
两种布局的对数似然比为 \(2(v(x)-v(x'))\)，因此
\[
              t_*=\frac{p}{2}\,\mathbb E_\mathcal C
                 \operatorname{sech}(v(x)-v(x')) .
\]
取 \(D_0=\Delta+\log4\)。由 (45) 得 \(|v(x)|\le D_0\) 的概率至少 \(1/2\)。
将这段分成 \(\lceil2D_0\rceil\) 个直径至多一的区间。
按条件区间概率的平方和，再用 Jensen，有
\[
 \boxed{\qquad
        \frac{p}{64(1+\Delta)}\le
        \frac{p}{8\cosh(1)\lceil2D_0\rceil}\le t_*\le\frac p2 .
       \qquad}                                                        \tag{46}
\]
这里使用 \(\cosh(1)<2\)、\(\log4<3/2\)。即使 \(p\) 很小，
只要三个相邻时长的对数迹差有界，一次真正的条件重抽就保住纯度的固定比例。

## 3　有限扫的精确任务

给报告的中心化标签 \(h\) 与 (35) 相同。对任何保条件律的核 \(U\)，记
\(\ell=1-\operatorname{Re}\langle h,Uh\rangle\)，编号确定处可置零。则
\[
                        t=\mathbb E[2w(1-w)\ell].                  \tag{47}
\]
取一个固定核及其伴随的乘积时，\(0\le\ell\le1\)。
若迭代算子满足 (36)，\(r\) 轮可用 \(1-(1-\gamma\ell)^r\) 作该处下端，
其中右端 \(\ell\) 是 (35) 的单轮释放率。无须在所有端点一律证明混合，
只需在 \(2w(1-w)\) 的倾斜下付足平均比例。
在每个固定有限 Wilson 格上，可用严格正的真实条件律作完整重抽，
也可运行遍历的条件热浴至 \(t\ge t_*/2\)。两者都没有给出细化时的工作量上端。
尤其只交换两只原圆某条切缝上的未平滑原链接时，不能由 (46) 宣称接受率有正下端。
