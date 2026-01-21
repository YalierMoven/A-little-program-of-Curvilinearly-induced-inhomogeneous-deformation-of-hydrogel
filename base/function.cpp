#include<iostream>
#include<fstream>
#include"D:/Database/C++/Base/Moven's math base/matrix.h"
#include"D:/Database/C++/Base/Moven's math base/unaryfunction.h"
#include"function.h"
#include"FastBinaryInversion.h"

const int N = 50;//离散节点数
const double DELTAX = 1.0 / double(N - 1);//节点间隔
const double delta = 1e-12;//差分精度
const double ALLOWABLE = 1e-7;//解精度

double MIU = -0.001;
double vN = 0.001;
double chi = 0.2;
double ALPHA = 0.2;
double lambdaZ = 1;
double nondimensionalT = 0.0015;
double nondimensionalF = 0;

double lambda_calculate_function(double x)
{
	double ans = 0;
	ans = pow(x, 6) * (MIU - log(1 - 1 / pow(x, 3))) - vN * pow(x, 5) - (1 - vN) * pow(x, 3) - chi;
	return ans;
}
double lambda()
{
	double lambda = 1.01;
	double derivation = (lambda_calculate_function(lambda + delta) - lambda_calculate_function(lambda - delta)) / (2 * delta);
	double check = -lambda_calculate_function(lambda) / derivation;
	lambda += check;

	while (abs(check) > delta)
	{
		derivation = (lambda_calculate_function(lambda + delta) - lambda_calculate_function(lambda - delta)) / (2 * delta);
		check = -lambda_calculate_function(lambda) / derivation;
		lambda += check;
	}
	//std::cout << "λ= " << lambda << std::endl << std::endl;
	return lambda;
}
double lambda0 = lambda();

Matrix initial_x()
{
	Matrix ans(N, 1);
	int i = 0;
	while (i < N)
	{
		ans(i, 0) = double(i) * DELTAX;
		i = i++;
	}
	return ans;
}
Matrix cordination = initial_x();
UnaryFunction X(DELTAX, cordination, cordination);//X坐标
UnaryFunction U = X * lambda0;//未知量

UnaryFunction J_calculate(UnaryFunction& u_tamp)
{
	UnaryFunction ans;
	ans = u_tamp / X * derivation(u_tamp) * lambda0 * lambdaZ;
	return ans;
}
//计算J=detF

UnaryFunction H_calculate(UnaryFunction& u_tamp)
{
	UnaryFunction I(DELTAX, u_tamp.x(), 1);
	UnaryFunction VN(DELTAX, u_tamp.x(), vN);
	UnaryFunction CHI(DELTAX, u_tamp.x(), chi);
	UnaryFunction derivationu = derivation(u_tamp);
	UnaryFunction J = J_calculate(u_tamp);

	UnaryFunction tamp1 = (derivationu * derivationu - 1) / J; tamp1 = VN * J * u_tamp * derivation(tamp1);
	UnaryFunction tamp2 = I - I / J; tamp2 = log(tamp2) + I / J + CHI / (J * J); tamp2 = derivation(tamp2) * J * u_tamp;
	UnaryFunction tamp3 = VN * (derivationu * derivationu - (u_tamp / X) * (u_tamp / X) - u_tamp * u_tamp * pow(lambda0 * ALPHA, 2)) * derivationu;

	UnaryFunction ans = tamp1 + tamp2 + tamp3;

	return ans;
}
//控制方程

double LeftBoundary(UnaryFunction& u_tamp)
{
	double ans = u_tamp.y().getValue(0, 0);
	return ans;
}
//左边界方程

double RightBoundary(UnaryFunction& u_tamp)
{
	UnaryFunction I(DELTAX, u_tamp.x(), 1);
	UnaryFunction VN(DELTAX, u_tamp.x(), vN);
	UnaryFunction CHI(DELTAX, u_tamp.x(), chi);
	UnaryFunction J = J_calculate(u_tamp);
	UnaryFunction K = I - I / J;

	UnaryFunction tamp = VN * (derivation(u_tamp) * derivation(u_tamp) - 1) + J * (log(K) + I / J + CHI / (J * J) - MIU);
	double ans = tamp.y().getValue(N - 1, 0);
	
	return ans;
}
//右边界方程

Matrix F_generate(UnaryFunction& u_tamp)
{
	Matrix F(N, 1, 0);
	UnaryFunction H = H_calculate(u_tamp);

	F = H.y();
	F(0, 0) = LeftBoundary(u_tamp);
	F(N - 1, 0) = RightBoundary(u_tamp);

	return F;
}
//生成方程列阵

Matrix K_generate(UnaryFunction& u_tamp)
{
	Matrix ans(N, N, 0);

	UnaryFunction plus;
	UnaryFunction minus;
	Matrix df;

	int i = 0;
	int j = 0;
	while (i < N)
	{
		plus = u_tamp;
		minus = u_tamp;

		plus.changeY(i, u_tamp.y().getValue(i, 0) + delta);
		minus.changeY(i, u_tamp.y().getValue(i, 0) - delta);

		df = (F_generate(plus) - F_generate(minus)) / (2 * delta);

		j = 0;
		while (j < N)
		{
			ans(j, i) = df(j, 0);
			j = j++;
		}

		i = i++;
	}

	return ans;
}
//生成Jacobean矩阵

void iterate(double alpha_tamp, double lambdaZ_tamp)
{
	using namespace std;
	//cout << "calculating..." << endl << endl;
	ALPHA = alpha_tamp;
	lambdaZ = lambdaZ_tamp;
	U = X * lambda0;
	Matrix F;
	Matrix K;
	Matrix tamp;
	double check = 1;
	UnaryFunction TAMP = X;

	while (true)
	{
		F = F_generate(U);
		K = K_generate(U);
		tamp = inverse(K) * F;
		check = norm_L2(tamp) / N;
		if (check > delta)
		{
			TAMP = UnaryFunction(DELTAX, X.x(), tamp);
			U = U - TAMP;
		}
		else
		{
			break;
		}
	}

}

double T_function(UnaryFunction& u_tamp)
{
	double ans = 0;
	UnaryFunction tamp = u_tamp * u_tamp * X;
	ans = lambda0 * vN * ALPHA * tamp.Calculate_Integral(0, N - 1) - nondimensionalT;
	return ans;
}
//扭矩边界方程

double T_calculate(UnaryFunction& u_tamp)
{
	double ans = 0;
	UnaryFunction tamp = U * U * X;
	ans = lambda0 * vN * ALPHA * tamp.Calculate_Integral(0, N - 1);
	return ans;
}

double F_function(UnaryFunction& u_tamp)
{
	UnaryFunction I(DELTAX, X.x(), 1);
	UnaryFunction VN(DELTAX, X.x(), vN);
	UnaryFunction CHI(DELTAX, X.x(), chi);
	UnaryFunction J = J_calculate(u_tamp);
	UnaryFunction K = I - I / J;

	UnaryFunction tamp = VN / J * (pow(lambda0 * lambdaZ, 2) - 1) + log(K) + I / J + CHI / (J * J) - MIU;
	tamp = u_tamp * derivation(u_tamp) * tamp;

	double ans = tamp.Calculate_Integral(0, N - 1) - nondimensionalF;
	return ans;
}
//轴力边界方程

double F_calculate(UnaryFunction& u_tamp)
{
	UnaryFunction I(DELTAX, X.x(), 1);
	UnaryFunction VN(DELTAX, X.x(), vN);
	UnaryFunction CHI(DELTAX, X.x(), chi);
	UnaryFunction J = J_calculate(U);
	UnaryFunction K = I - I / J;

	UnaryFunction tamp = VN / J * (pow(lambda0 * lambdaZ, 2) - 1) + log(K) + I / J + CHI / (J * J) - MIU;
	tamp = u_tamp * derivation(u_tamp) * tamp;

	double ans = tamp.Calculate_Integral(0, N - 1);
	return ans;
}

Matrix G_generate(double alpha_tamp, double lambdaZ_tamp)
{
	Matrix ans(2, 1, 0);
	iterate(alpha_tamp, lambdaZ_tamp);
	ans(0, 0) = T_function(U);
	ans(1, 0) = F_function(U);
	return ans;
}
//二次迭代方程列阵

Matrix S_generate(double alpha_tamp, double lambdaZ_tamp)
{
	const double Delta = 1e-9;
	Matrix ans(2, 2, 0);
	Matrix dg;
	
	dg = (G_generate(alpha_tamp + Delta, lambdaZ_tamp) - G_generate(alpha_tamp - Delta, lambdaZ_tamp)) / (2 * Delta);
	ans(0, 0) = dg(0, 0);
	ans(1, 0) = dg(1, 0);

	dg = (G_generate(alpha_tamp, lambdaZ_tamp + Delta) - G_generate(alpha_tamp, lambdaZ_tamp - Delta)) / (2 * Delta);
	ans(0, 1) = dg(0, 0);
	ans(1, 1) = dg(1, 0);

	return ans;
}
//生成Jacobean矩阵

void solve_caseI(double T_tamp, double F_tamp)
{
	using namespace std;

	lambda0 = lambda();

	nondimensionalT = T_tamp;
	nondimensionalF = F_tamp;

	Matrix Y({ 0.03,1 }, 2, 1);
	Matrix G;
	Matrix S;
	Matrix tamp;
	double check = 1;

	cout << "μ= " << MIU << endl << "vN= " << vN << endl << "X= " << chi << endl << "T= " << nondimensionalT << endl << "F= " << nondimensionalF << endl;
	while (true)
	{
		G = G_generate(Y(0, 0), Y(1, 0));
		S = S_generate(Y(0, 0), Y(1, 0));
		tamp = inverse(S) * G;
		check = norm_L2(tamp) / 2;
		//cout << "T= " << nondimensionalT << endl << "F= " << nondimensionalF << endl << "α= " << Y(0, 0) << endl << "λz= " << Y(1, 0) << endl << "check= " << check << endl << endl;
		if (check > ALLOWABLE)
		{
			Y = Y - tamp;
		}
		else
		{
			break;
		}
	}
	ALPHA = Y(0, 0);
	lambdaZ = Y(1, 0);
	cout << "α= " << Y(0, 0) << endl << "λz= " << Y(1, 0) << endl << "check= " << check << endl << endl;
	iterate(ALPHA, lambdaZ);
}

double lambdaZRelationship(double alpha_tamp)
{
	using namespace std;

	const double deltatamp = 0.1;
	double lambdaz_tampA = 1;
	double lambdaz_tampB = 1;
	double lambdaz_tamp = 0;

	iterate(alpha_tamp, lambdaz_tampA);
	double a = T_function(U);
	double b = a;
	double tamp = 0;

	bool check = (a > 0 && b > 0) || (a < 0 && b < 0);
	while (check)
	{
		lambdaz_tampA = lambdaz_tampA - deltatamp;
		iterate(alpha_tamp, lambdaz_tampA);
		a = T_function(U);

		lambdaz_tampB = lambdaz_tampB + deltatamp;
		iterate(alpha_tamp, lambdaz_tampB);
		b = T_function(U);

		check = (a > 0 && b > 0) || (a < 0 && b < 0);
		//cout << "lambdaz_tampA= " << lambdaz_tampA << "  a= " << a << endl;
		//cout << "lambdaz_tampB= " << lambdaz_tampB << "  b= " << b << endl << endl;
	}

	check = true;
	while (check)
	{
		lambdaz_tamp = (lambdaz_tampA + lambdaz_tampB) / 2;
		iterate(alpha_tamp, lambdaz_tamp);
		tamp = T_function(U);
		if ((a > 0 && tamp > 0) || (a < 0 && tamp < 0))
		{
			lambdaz_tampA = lambdaz_tamp;
			a = tamp;
		}
		else
		{
			lambdaz_tampB = lambdaz_tamp;
			b = tamp;
		}
		check = abs(lambdaz_tampA - lambdaz_tampB) > ALLOWABLE;
		//cout << lambdaz_tamp << "  " << tamp << endl;
	}

	return lambdaz_tamp;
}

void solve_caseII(double T_tamp, double F_tamp)
{
	using namespace std;

	lambda0 = lambda();

	nondimensionalT = T_tamp;
	nondimensionalF = F_tamp;
	cout << "μ= " << MIU << endl << "vN= " << vN << endl << "X= " << chi << endl << "T= " << nondimensionalT << endl << "F= " << nondimensionalF << endl;

	double alpha_tampA = 0;
	double alpha_tampB = 0;
	double alpha_tamp = 0;

	iterate(alpha_tampA, lambdaZRelationship(alpha_tampA));
	double a = F_function(U);
	double b = a;
	double tamp = 0;

	bool check = (a >= 0 && b >= 0) || (a <= 0 && b <= 0);
	while (check)
	{
		alpha_tampB = alpha_tampB + 0.1;
		iterate(alpha_tampB, lambdaZRelationship(alpha_tampB));
		b = F_function(U);
		check = (a >= 0 && b >= 0) || (a <= 0 && b <= 0);
	}

	check = true;
	while (check)
	{
		alpha_tamp = (alpha_tampA + alpha_tampB) / 2;
		iterate(alpha_tamp, lambdaZRelationship(alpha_tamp));
		tamp = F_function(U);
		if ((a > 0 && tamp > 0) || (a < 0 && tamp < 0))
		{
			alpha_tampA = alpha_tamp;
			a = tamp;
		}
		else
		{
			alpha_tampB = alpha_tamp;
			b = tamp;
		}
		check = abs(alpha_tampA - alpha_tampB) > ALLOWABLE;
	}

	cout << "α= " << ALPHA << endl << "λz= " << lambdaZ << endl << "check= " << tamp << endl << endl;
}

void output()
{
	using namespace std;

	ofstream outfile;
	int i = 0;

	outfile.open("data/u-solution.csv");
	while (i < N)
	{
		outfile << U.x().getValue(i, 0) << "," << U.y().getValue(i, 0) << "," << U.y().getValue(i, 0) / U.x().getValue(i, 0) << endl;
		i = i++;
	}
	outfile.close();
}

void solvemap()
{
	using namespace std;

	ofstream outfile;
	int i = 0;
	int j = 0;
	double t = 0;
	double f = 0;

	outfile.open("data/solvemap.csv");
	while (f < 1e-3)
	{
		f = -1e-3 + double(i) * 5e-5;
		t = 0;
		j = 0;
		while (t < 1e-3)
		{
			t = 5e-5 * double(j);
			solve_caseI(t, f);
			outfile << t << "," << f << "," << abs(ALPHA) << "," << lambdaZ << endl;
			j = j++;
		}
		i = i++;
	}
	outfile.close();
}

void u_x_T()
{
	using namespace std;

	ofstream outfile;
	double T_tamp = 0.0001;
	UnaryFunction J;
	int i = 0;
	int j = 0;
	UnaryFunction ratio;

	outfile.open("data/u_x_T.csv");
	while (T_tamp < 0.005)
	{
		T_tamp = double(i) * 0.0001;
		solve_caseI(T_tamp, 0);
		J = J_calculate(U);
		ratio = U / X / lambda0;
		j = 0;
		while (j < N)
		{
			outfile << U.x().getValue(j, 0) << "," << T_tamp << "," << U.y().getValue(j, 0) << "," << ratio.y().getValue(j,0) << "," << ALPHA << "," << lambdaZ << "," << J.y().getValue(j, 0) / pow(lambda0, 3) << endl;
			j = j++;
		}
		i = i++;
	}
	outfile.close();
}

void radialstretch()
{
	using namespace std;

	ofstream outfile;
	UnaryFunction tamp;
	Matrix ans[10];
	double T_tamp = 0;
	double deltaT = 0.0001;
	int i = 0;
	int j = 0;

	i = 0;
	while (i < 10)
	{
		//tamp = X;
		solve_caseI(T_tamp, 0);
		tamp = derivation(U) / lambda0;
		ans[i] = tamp.y();
		T_tamp += deltaT;
		i = i++;
	}

	outfile.open("data/stretch.csv");
	i = 0;
	while (i < N)
	{
		j = 0;
		outfile << X.y().getValue(i, 0);
		while (j < 10)
		{
			outfile << "," << ans[j].getValue(i, 0);
			j = j++;
		}
		outfile << endl;
		i = i++;
	}
	outfile.close();
}

void alphaAndlambdaz_T_miu()
{
	using namespace std;

	ofstream outfile;
	double T_tamp = 0;
	int i = 0;
	int j = 0;

	outfile.open("data/alphaAndlambdaz_T_miu.csv");
	while (T_tamp < 1e-3)
	{
		T_tamp = double(i) * 5e-5;
		MIU = -0.001;
		lambda0 = lambda();
		j = 0;
		while (abs(MIU) <= 0.1)
		{
			solve_caseI(T_tamp, 0);
			outfile << T_tamp << "," << MIU << "," << ALPHA << "," << lambdaZ << endl;
			MIU = MIU * pow(10, 0.05);
			lambda0 = lambda();
			j = j++;
		}
		i = i++;
	}
	outfile.close();
}

void alphaAndlambdaz_T_vN()
{
	using namespace std;

	ofstream outfile;
	double T_tamp = 0;
	int i = 0;
	int j = 0;

	outfile.open("data/alphaAndlambdaz_T_vN.csv");
	while (T_tamp < 1e-3)
	{
		T_tamp = double(i) * 1e-4;
		vN = 0.001;
		lambda0 = lambda();
		j = 0;
		while (vN<=0.011)
		{
			solve_caseI(T_tamp, 0);
			outfile << T_tamp << "," << vN << "," << abs(ALPHA) << "," << lambdaZ << endl;
			vN = vN * pow(10, 0.025);
			lambda0 = lambda();
			j = j++;
		}
		i = i++;
	}
	outfile.close();
}

void alphaAndlambdaz_T_chi()
{
	using namespace std;

	ofstream outfile;
	double T_tamp = 0;
	int i = 0;
	int j = 0;

	outfile.open("data/alphaAndlambdaz_T_chi.csv");
	while (T_tamp < 1e-3)
	{
		T_tamp = double(i) * 5e-5;
		chi = 0;
		lambda0 = lambda();
		j = 0;
		while (chi <= 0.5)
		{
			solve_caseI(T_tamp, 0);
			outfile << T_tamp << "," << chi << "," << abs(ALPHA) << "," << lambdaZ << endl;
			chi = chi + 0.025;
			lambda0 = lambda();
			j = j++;
		}
		i = i++;
	}
	outfile.close();
}

