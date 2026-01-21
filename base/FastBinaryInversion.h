#pragma once

#include<iostream>
#include"D:/Database/C++/Base/Moven's math base/matrix.h"

class FastBinaryInversion
{
public:
	
	FastBinaryInversion();

	FastBinaryInversion(Matrix& x_tamp, Matrix& y_tamp, Matrix& f_tamp, Matrix& g_tamp);

	void map();

	void calculate(double x, double y, double& f_ans, double& g_ans);

	Matrix K(double x, double y);

	void print();

private:
	int number;
	Matrix x;
	Matrix y;
	Matrix f;
	Matrix g;
	Matrix A;
	Matrix B;
};
