#include<iostream>
#include"D:/Database/C++/Base/Moven's math base/matrix.h"
#include"FastBinaryInversion.h"

FastBinaryInversion::FastBinaryInversion()
{

}

FastBinaryInversion::FastBinaryInversion(Matrix& x_tamp, Matrix& y_tamp, Matrix& f_tamp, Matrix& g_tamp)
{
	number = x_tamp.mSize();
	x = x_tamp;
	y = y_tamp;
	f = f_tamp;
	g = g_tamp;
	map();
}

Matrix XYgeneration(double tamp, int N)
{
	Matrix ans(N, 1, 0);
	int i = 0;

	ans(i, 0) = 1;

	i = 1;
	while (i < N)
	{
		ans(i, 0) = pow(tamp, double(i));
		i = i++;
	}

	return ans;
}

Matrix PartialXYgeneration(double tamp, int N)
{
	Matrix ans(N, 1, 0);
	int i = 0;

	ans(i, 0) = 0;
	i = 1;
	ans(i, 0) = 1;

	i = 2;
	while (i < N)
	{
		ans(i, 0) = double(i) * pow(tamp, double(i - 1));
		i = i++;
	}

	return ans;
}

void FastBinaryInversion::map()
{
	Matrix PHI(number, number, 0);
	Matrix PSI(number, number, 0);

	Matrix phi_tamp(number, 1, 0);
	Matrix psi_tamp(number, 1, 0);

	int i = 0;
	int j = 0;

	while (i < number)
	{
		phi_tamp = XYgeneration(x(i, 0), number);
		psi_tamp = XYgeneration(y(i, 0), number);

		j = 0;
		while (j < number)
		{
			PHI(j, i) = phi_tamp(j, 0);
			PSI(j, i) = psi_tamp(j, 0);
			j = j++;
		}

		i = i++;
	}
	
	PSI = transMatrix(PSI);
	A = inverse(PSI) * f * inverse(PHI);
	B = inverse(PSI) * g * inverse(PHI);
}

void FastBinaryInversion::calculate(double x, double y, double& f_ans, double& g_ans)
{
	Matrix phi= XYgeneration(x, number);
	Matrix psi= XYgeneration(y, number);

	Matrix fans = transMatrix(psi) * A * phi;
	Matrix gans = transMatrix(psi) * B * phi;

	f_ans = fans(0, 0);
	g_ans = fans(0, 0);
}

Matrix FastBinaryInversion::K(double x, double y)
{
	Matrix phi = XYgeneration(x, number);
	Matrix psi = XYgeneration(y, number);
	Matrix phi_partial = PartialXYgeneration(x, number);
	Matrix psi_partial = PartialXYgeneration(y, number);

	Matrix k(2, 2, 0);
	Matrix tamp;

	tamp = transMatrix(psi) * A * phi_partial;
	k(0, 0) = tamp(0, 0);

	tamp = transMatrix(psi_partial) * A * phi;
	k(0, 1) = tamp(0, 0);

	tamp = transMatrix(psi) * B * phi_partial;
	k(1, 0) = tamp(0, 0);

	tamp = transMatrix(psi_partial) * B * phi;
	k(1, 1) = tamp(0, 0);

	return k;
}

void FastBinaryInversion::print()
{
	printMatrix(A);
}
