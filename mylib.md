#include <iostream>
#include <vector>
#include <cmath>
#include <cfloat>
#include <algorithm>
#include <climits>
#include <map>
#include <gsl/gsl_multifit.h>
#include <gsl/gsl_statistics.h>
#include <gsl/gsl_statistics_float.h>
//#include <gsl/gsl_rstat.h>
#include "utils_cflows.h"
namespace myutils {
    class Comp {
        std::vector<float>& t;
        public:
            Comp(std::vector<float>& v) : t(v) {
                
            }
            bool operator()(int i1, int i2) {
                return (t[i1] < t[i2]);
            }
    };
    // Default constructor
    utils_cflows::utils_cflows () {}

    // Destructor
    utils_cflows::~utils_cflows () {}

    // Return the std
    float utils_cflows::stdDev (vector<float> &dIn) {
        float mean = 0.0;
        float siz = 0.0;
        float diff;
        
        for (unsigned i=0; i<dIn.size(); ++i){
            if (isfinite(dIn[i])){
                siz += 1.0;
                mean += dIn[i];
            }
        }
        mean /= siz;
        float sum_sq = 0.0;
        for (unsigned i=0; i<dIn.size(); ++i){
            if (isfinite(dIn[i])){
                diff = dIn[i] - mean;
                sum_sq += diff * diff;
            }
        }
        if (siz>0) return sqrt(sum_sq / siz);
        else return NAN;
    }
    // Return the var
    float utils_cflows::var (vector<float> &dIn) {
        float mean = 0.0;
        float siz = 0.0;
        float diff;
        
        for (unsigned i=0; i<dIn.size(); ++i){
            if (isfinite(dIn[i])){
                siz += 1.0;
                mean += dIn[i];
            }
        }
        mean /= siz;
        float sum_sq = 0.0;
        for (unsigned i=0; i<dIn.size(); ++i){
            if (isfinite(dIn[i])){
                diff = dIn[i] - mean;
                sum_sq += diff * diff;
            }
        }
        if (siz>0) return (sum_sq / siz);
        else return NAN;
    }
    // Return mean
    float utils_cflows::mean (vector<float> &dIn) {
        float avr = 0.0;
        float siz = 0.0;
        
        for (unsigned i=0; i<dIn.size(); ++i){
            if (isfinite(dIn[i])){
                siz += 1.0;
                avr += dIn[i];
            }
        }
        if (siz>0) return avr/siz;
        else return NAN;
    }
    // Return wmean
    float utils_cflows::wmean (vector<float> &dIn) {
        float wavr = 0.0;
        float wsiz = 0.0;
        
        for (unsigned i=0; i<dIn.size(); ++i){
            if (isfinite(dIn[i])){
                wavr += dIn[i]*wsiz;
                wsiz += (float) i;
            }
        }
        if (wsiz>0) return wavr/wsiz;
        else return NAN;
    }
    // Return gmean
    float utils_cflows::gmean (vector<float> &dIn) {
        float gavr = 0.0;
        float gsiz = 0.0;
        int neg = 0;
        for (unsigned i=0; i<dIn.size(); ++i){
            if (isfinite(dIn[i])){
                gavr += log(fabs(dIn[i]));
                gsiz += 1.0;
                if (dIn[i]<0) neg+=1;
            }
        }
        if (gsiz>0) return pow(-1.0,neg)*exp(gavr/gsiz);
        else return NAN;
    }
    // Return hmean
    float utils_cflows::hmean (vector<float> &dIn) {
        float havr = 0.0;
        float hsiz = 0.0;
        
        for (unsigned i=0; i<dIn.size(); ++i){
            if (isfinite(dIn[i]) && fabs(dIn[i])>1e-8){
                havr += 1.0/(float)dIn[i];
                hsiz += 1.0;
            }
        }
        if (fabs(havr)>1e-8) return hsiz/havr;
        else return NAN;
    }
    // Return median
    float utils_cflows::median (vector<float> &dIn) {
        size_t size = dIn.size();
        if (size == 0) return NAN;  // Undefined
        else
        {
            std::sort(dIn.begin(), dIn.end());
            if (size % 2 == 0) return (dIn[size / 2 - 1] + dIn[size / 2]) / 2;
            else return dIn[size / 2];
        }
    }
    // Return Max
    float utils_cflows::max (vector<float> &dIn) {
        float val=NAN;
        for (unsigned i=0; i<dIn.size(); ++i){
            if (isfinite(val)){
                if (dIn[i]>val) val = dIn[i];
            }
            else {
                if (isfinite(dIn[i])) val = dIn[i];
            }
        }
        return val;
    }
    // Return Min
    float utils_cflows::min (vector<float> &dIn) {
        float val=NAN;
        for (unsigned i=0; i<dIn.size(); ++i){
            if (isfinite(val)){
                if (dIn[i]<val) val = dIn[i];
            }
            else {
                if (isfinite(dIn[i])) val = dIn[i];
            }
        }
        return val;
    }
	    // Return ts arg Max
    float utils_cflows::arg_max (vector<float> &dIn) {
        unsigned index=INT_MAX;
		float val = NAN;
		unsigned asize = dIn.size();
        for (unsigned i=0; i<asize; ++i){
            if (isfinite(val)){
                if (dIn[i]>val) {index = asize-i-1;val = dIn[i];}
            }
            else {
                if (isfinite(dIn[i])) {index = asize-i-1;val = dIn[i];}
            }
        }
        if (index < INT_MAX) return index;
		else return NAN;
    }
 	    // Return ts arg Min
    float utils_cflows::arg_min (vector<float> &dIn) {
        unsigned index=INT_MAX;
		float val = NAN;
		unsigned asize = dIn.size();
        for (unsigned i=0; i<asize; ++i){
            if (isfinite(val)){
                if (dIn[i]<val) {index = asize-i-1;val = dIn[i];}
            }
            else {
                if (isfinite(dIn[i])) {index = asize-i-1;val = dIn[i];}
            }
        }
        if (index < INT_MAX) return index;
		else return NAN;
    }
	// Return IR of data
	float utils_cflows::ir (vector<float> &dIn) {
        float val=NAN;
		float avr = utils_cflows::mean (dIn);
        float std = utils_cflows::stdDev (dIn);
        if ( std > 1e-8)
			val=avr/std;
        
       
        return val;
    }
	// Return number of positive / negative between 2 consecutive days
	float utils_cflows::posnegratio (vector<float> &dIn) {
        float val=NAN;
		int p = dIn.size();
            float deltaP = 0.0;
            float deltaN = 0.0;
            for (int ix=p-1; ix>1;--ix){
                if (dIn[ix]>dIn[ix-1])
                    deltaP += 1.0;
				else deltaN += 1.0;
            }
            if (deltaN>1e-8) val = deltaP/deltaN;
        return val;
    }
	
	// Return asolute delta of positive / negative between 2 consecutive days
	float utils_cflows::aslposnegratio (vector<float> &dIn) {
        float val=NAN;
		unsigned p = dIn.size();
		vector<float> pos;
		vector<float> neg;
		for (int ix=p-1; ix>1;--ix){
                if (dIn[ix]>dIn[ix-1])
				pos.push_back(dIn[ix]-dIn[ix-1]);	
		   else neg.push_back(dIn[ix-1]-dIn[ix]);
		}
		float avrP = utils_cflows::mean(pos);
		float avrN = utils_cflows::mean(neg);
		if (fabs(avrN)>1e-8) val = avrP/fabs(avrN)-1.0;
        return val;
    }
    // Return range
    float utils_cflows::range(vector<float> &arrin, float data) {
        float min_x = min(arrin);
        float max_x = max(arrin);
        float dist = max_x-min_x;
        if (dist>1e-8) return (data-min_x)/dist;
        else return NAN;
    }
	    // Return skewness
    float utils_cflows::skew (vector<float> &dIn) {
        float val=NAN;
        unsigned asize = dIn.size();
		double arr[asize];
        unsigned count = 0;
		for (unsigned ix=0; ix<dIn.size();++ix){
			if (isfinite(dIn[ix]))
            {arr[count]=(double) dIn[ix];count=count+1;}
		}
        
		if (count >=1)
			val = gsl_stats_skew(arr,1,count);
        return val;
    }
	// Return kurtosis
    float utils_cflows::kurtosis (vector<float> &dIn) {
         float val=NAN;
        unsigned asize = dIn.size();
		double arr[asize];
        unsigned count = 0;
		for (unsigned ix=0; ix<dIn.size();++ix){
			if (isfinite(dIn[ix]))
            {arr[count]=(double) dIn[ix];count=count+1;}
		}
		if (count >=1)
			val = gsl_stats_skew(arr,1,count);
        return val;
    }
	
	    // Return sum
    float utils_cflows::sum (vector<float> &dIn) {
        float avr = 0.0;
        float siz = 0.0;
        for (unsigned i=0; i<dIn.size(); ++i){
            if (isfinite(dIn[i])){
                siz += 1.0;
                avr += dIn[i];
            }
        }
        if (siz>0) return avr;
        else return NAN;
    }
  // https://gist.github.com/HenryDane/e9790dcaed1648053ae9ed52b7d066b4
    float utils_cflows::partial_corr(vector<float> &arrin1, vector<float>  &arrin2, vector<float>  &factor, int minValid){
		vector<float> arr1(arrin1.size());
		vector<float> arr2(arrin1.size());
		vector<float> fact(arrin1.size());
		int count=0;
		float results=NAN;
		for (unsigned i=0;i<arrin1.size();++i)
		{
			if (isfinite(arrin1[i]) && isfinite(arrin2[i]) && isfinite(factor[i]) )
			{
				arr1[count]=arrin1[i];
				arr2[count]=arrin2[i];
				fact[count]=factor[i];
				count=count+1;
			}
		}
		if (count < minValid) return results;
		
		int num = -1;
		// sums
		double sum_a = 0; // a is arr1
		double sum_b=0; // b is arr2
		double sum_z = 0; // c is factor
		double sum_ab = 0;
		double sum_bz = 0;
		double sum_az = 0;
		
		// squred sums
		double sum_aa = 0;
		double sum_bb = 0;
		double sum_zz = 0;
		
		// caclulate sums
		for (unsigned i=0;i<count;i++)
		{
			sum_a += arr1[i];
			sum_b +=arr2[i];
			sum_z += fact[i];
			
			sum_aa += arr1[i]*arr1[i];
			sum_bb += arr2[i]*arr2[i];
			sum_zz += fact[i]*fact[i];
			
			sum_ab += arr1[i]*arr2[i];
			sum_az += arr1[i]*fact[i];
			sum_bz += arr2[i]*fact[i];
									
		}
		// step three : SS_Xs
		double ss_a = sum_aa - (pow(sum_a, 2) / num);
		double ss_b = sum_bb - (pow(sum_b, 2) / num);
		double ss_z = sum_zz - (pow(sum_z, 2) / num);

		// step five : SP_XYs
		double sp_ab = sum_ab - ((sum_a * sum_b) / num);
		double sp_az = sum_az - ((sum_a * sum_z) / num);
		double sp_bz = sum_bz - ((sum_b * sum_z) / num);

		// step six : r_XYs
		double r_ab = sp_ab / sqrt(ss_a * ss_b);
		double r_az = sp_az / sqrt(ss_a * ss_z);
		double r_bz = sp_bz / sqrt(ss_b * ss_z);

		// step seven : result
		float r_ab_nz = (r_ab - (r_az * r_bz)) / sqrt((1 - pow(r_az, 2)) * (1 - pow(r_bz, 2)));
		results=r_ab_nz;
		return results;
	}
	float utils_cflows::correlation(vector<float> &arrin1, vector<float>  &arrin2, int minValid){
		vector<float> arr1(arrin1.size());
		vector<float> arr2(arrin1.size());
		int count=0;
		float results=NAN;
		for (unsigned i=0;i<arrin1.size();++i)
		{
			if (isfinite(arrin1[i]) && isfinite(arrin2[i]) )
			{
				arr1[count]=arrin1[i];
				arr2[count]=arrin2[i];
				count=count+1;
			}
		}
		if (count < minValid) return results;
		float volmean1=utils_cflows::mean(arr1);
		float volmean2=utils_cflows::mean(arr2);
		float std1=utils_cflows::stdDev(arr1);
		float std2=utils_cflows::stdDev(arr2);
		vector <float> product(count);
		for (unsigned ii=0;ii<count;++ii)
		{
			product[ii]=(arr1[ii]-volmean1)*(arr2[ii]-volmean2);
		}
		float volmeanprod=utils_cflows::mean(product);	
		if ( std1 > 1e-8 && std2 > 1e-8)
			results=(volmeanprod)/(std1*std2);
		return results;
	}
	
	float utils_cflows::covariance(vector<float> &arrin1, vector<float> &arrin2, int minValid){
		vector<float> arr1(arrin1.size());
		vector<float> arr2(arrin1.size());
		int count=0;
		float results=NAN;
		for (unsigned i=0;i<arrin1.size();++i)
		{
			if (isfinite(arrin1[i]) && isfinite(arrin2[i]) )
			{
				arr1[count]=arrin1[i];
				arr2[count]=arrin2[i];
				count=count+1;
			}
		}
		if (count < minValid) return results;
		float volmean1=utils_cflows::mean(arr1);
		float volmean2=utils_cflows::mean(arr2);

		vector <float> product(count);
		for (unsigned ii=0;ii<count;++ii)
		{
			product[ii]=(arr1[ii]-volmean1)*(arr2[ii]-volmean2);
		}
		float volmeanprod=utils_cflows::mean(product);	

		results=volmeanprod;
		return results;
	}
	
	float utils_cflows::scorrelation(vector<float> &arrin1, vector<float> &arrin2, int minValid){
		vector<float> arr1(arrin1.size());
		vector<float> arr2(arrin1.size());
		int count=0;
		float results=NAN;
		for (unsigned i=0;i<arrin1.size();++i)
		{
			if (isfinite(arrin1[i]) && isfinite(arrin2[i]) )
			{
				arr1[count]=arrin1[i];
				arr2[count]=arrin2[i];
				count=count+1;
			}
		}
		if (count < minValid) return results;
		vector<float> volarr1=utils_cflows::ts_rank(arr1);
		vector<float> volarr2=utils_cflows::ts_rank(arr2);
		float sum = 0.0;

		for (unsigned ii=0;ii<count;++ii)
		{
			sum = sum+ (volarr1[ii]-volarr2[ii])*(volarr1[ii]-volarr2[ii]);
		}
	
		results=1-6*sum*count/(count*count-1);
		return results;
	}
	
    vector<float> utils_cflows::regression(vector<float> &arrin1, vector<float> &arrin2, int minValid){
        // arrin1[0] is latest data
        vector<float> arr1(arrin1.size());
		vector<float> arr2(arrin2.size());
        vector<float> results(2);
        results[0]=NAN;
        results[1]=NAN;
		unsigned count=0;
		
		for (int i=0;i<arrin1.size();++i)
		{
			if (isfinite(arrin1[i]) && isfinite(arrin2[i]) )
			{
				arr1[count]=arrin1[i];
				arr2[count]=arrin2[i];
				count=count+1;
			}
		}
        if (count < minValid ) return results;
        int nRow = count;
        int nCol = 2;
        gsl_matrix *arrayX2;
        gsl_vector *arrayY2, *coeff2;
        gsl_multifit_linear_workspace *workTmp;
        gsl_matrix *covTmp;
        
        arrayX2=gsl_matrix_alloc(nRow,nCol);
        arrayY2 = gsl_vector_alloc(nRow);
        coeff2 = gsl_vector_alloc(nCol);
        
        for (int ri= 0; ri < nRow;++ri )
        {
            gsl_vector_set(arrayY2, nRow -1 -ri, arr1[ri]);
            gsl_matrix_set(arrayX2, nRow -1-ri, 0, 1.0);
            gsl_matrix_set(arrayX2, nRow -1-ri, 1, arr2[ri]);
        }

        covTmp = gsl_matrix_alloc(nCol, nCol); //this is an output
		workTmp = gsl_multifit_linear_alloc(nRow,nCol);
		
		double chisqTmp;

        // now do the fit
        gsl_multifit_linear (arrayX2, arrayY2, coeff2, covTmp, &chisqTmp, workTmp);

		gsl_multifit_linear_free(workTmp);        

        results[1] = gsl_vector_get(coeff2,1);
        results[0] = gsl_vector_get(coeff2,0);
        gsl_matrix_free(arrayX2);
        gsl_matrix_free(covTmp);
        gsl_vector_free(arrayY2);
        gsl_vector_free(coeff2);
        return results;
    }
	
	vector<float> utils_cflows::regression2d(vector<float> &arrin1, vector<float> &arrin2, vector<float> &arrin3, int minValid){
        // arrin1[0] is latest data
        vector<float> arr1(arrin1.size());
		vector<float> arr2(arrin2.size());
		vector<float> arr3(arrin3.size());
        vector<float> results(3);
        results[0]=NAN;
        results[1]=NAN;
		results[2]=NAN;
		unsigned count=0;
		
		for (int i=0;i<arrin1.size();++i)
		{
			if (isfinite(arrin1[i]) && isfinite(arrin2[i]) && isfinite(arrin3[i])  )
			{
				arr1[count]=arrin1[i];
				arr2[count]=arrin2[i];
				arr3[count]=arrin3[i];
				count=count+1;
			}
		}
        if (count < minValid ) return results;
        int nRow = count;
        int nCol = 3;
        gsl_matrix *arrayX2;
        gsl_vector *arrayY2, *coeff2;
        gsl_multifit_linear_workspace *workTmp;
        gsl_matrix *covTmp;
        
        arrayX2=gsl_matrix_alloc(nRow,nCol);
        arrayY2 = gsl_vector_alloc(nRow);
        coeff2 = gsl_vector_alloc(nCol);
        
        for (int ri= 0; ri < nRow;++ri )
        {
            gsl_vector_set(arrayY2, nRow -1 -ri, arr1[ri]);
            gsl_matrix_set(arrayX2, nRow -1-ri, 0, 1.0);
            gsl_matrix_set(arrayX2, nRow -1-ri, 1, arr2[ri]);
			gsl_matrix_set(arrayX2, nRow -1-ri, 2, arr3[ri]);
        }

        covTmp = gsl_matrix_alloc(nCol, nCol); //this is an output
		workTmp = gsl_multifit_linear_alloc(nRow,nCol);
		
		double chisqTmp;

        // now do the fit
        gsl_multifit_linear (arrayX2, arrayY2, coeff2, covTmp, &chisqTmp, workTmp);

		gsl_multifit_linear_free(workTmp);        
		results[2] = gsl_vector_get(coeff2,2);
        results[1] = gsl_vector_get(coeff2,1);
        results[0] = gsl_vector_get(coeff2,0);
        gsl_matrix_free(arrayX2);
        gsl_matrix_free(covTmp);
        gsl_vector_free(arrayY2);
        gsl_vector_free(coeff2);
        return results;
    }
      

	vector<float> utils_cflows::regression3d(vector<float> &arrin1, vector<float> &arrin2, vector<float> &arrin3,  vector<float> &arrin4, int minValid){
        // arrin1[0] is latest data
        vector<float> arr1(arrin1.size());
		vector<float> arr2(arrin2.size());
		vector<float> arr3(arrin3.size());
		vector<float> arr4(arrin4.size());
        vector<float> results(4);
        results[0]=NAN;
        results[1]=NAN;
		results[2]=NAN;
		results[3]=NAN;
		unsigned count=0;
		
		for (int i=0;i<arrin1.size();++i)
		{
			if (isfinite(arrin1[i]) && isfinite(arrin2[i]) && isfinite(arrin3[i]) && isfinite(arrin4[i])  )
			{
				arr1[count]=arrin1[i];
				arr2[count]=arrin2[i];
				arr3[count]=arrin3[i];
				arr4[count]=arrin4[i];
				count=count+1;
			}
		}
        if (count < minValid ) return results;
        int nRow = count;
        int nCol = 4;
        gsl_matrix *arrayX2;
        gsl_vector *arrayY2, *coeff2;
        gsl_multifit_linear_workspace *workTmp;
        gsl_matrix *covTmp;
        
        arrayX2=gsl_matrix_alloc(nRow,nCol);
        arrayY2 = gsl_vector_alloc(nRow);
        coeff2 = gsl_vector_alloc(nCol);
        
        for (int ri= 0; ri < nRow;++ri )
        {
            gsl_vector_set(arrayY2, nRow -1 -ri, arr1[ri]);
            gsl_matrix_set(arrayX2, nRow -1-ri, 0, 1.0);
            gsl_matrix_set(arrayX2, nRow -1-ri, 1, arr2[ri]);
			gsl_matrix_set(arrayX2, nRow -1-ri, 2, arr3[ri]);
			gsl_matrix_set(arrayX2, nRow -1-ri, 3, arr4[ri]);
        }

        covTmp = gsl_matrix_alloc(nCol, nCol); //this is an output
		workTmp = gsl_multifit_linear_alloc(nRow,nCol);
		
		double chisqTmp;

        // now do the fit
        gsl_multifit_linear (arrayX2, arrayY2, coeff2, covTmp, &chisqTmp, workTmp);

		gsl_multifit_linear_free(workTmp); 
		results[3] = gsl_vector_get(coeff2,3);		
		results[2] = gsl_vector_get(coeff2,2);
        results[1] = gsl_vector_get(coeff2,1);
        results[0] = gsl_vector_get(coeff2,0);
        gsl_matrix_free(arrayX2);
        gsl_matrix_free(covTmp);
        gsl_vector_free(arrayY2);
        gsl_vector_free(coeff2);
        return results;
    }	  
        
	vector<float> utils_cflows::ts_rank(vector<float> &arrin) {
        vector<float> x(arrin);
        int i, j, k, n;
        vector<int> xmap;
        for (unsigned i = 0; i < x.size(); ++i) {
            if (isfinite(x[i])) {
                xmap.push_back(i);
            }
        }
        
        n= xmap.size();
        if (n <=1) {
            return x;
        }
        
        std::sort(xmap.begin(), xmap.end(), Comp(x));
        float d = n - 1;
        for(i = 0; i < n;) {
            for( j = i + 1;
                j < n && ((x[xmap[j]] == x[xmap[i]]) || (fabs(x[xmap[j]] - x[xmap[i]]) <=
                                                         ((fabs(x[xmap[j]]) + fabs(x[xmap[i]]))*1.0e-09)));
                                                         ++j) {}
            --j;
            float val = (i + j) / d / 2.0;
            for (k = i; k<= j; ++k) {
                x[xmap[k]] = val;
            }
            i= j + 1;
        }
        return x;
    }    
    //Group operation
    vector<float> utils_cflows::groupOps(vector<float> &din, vector<long int> &group, int ops) {
        vector<float> result(din.size(),NAN);
        if (din.size()!=group.size()) return result;
        map<int,int> grId;
        for (unsigned ix=0; ix<group.size(); ++ix){
            if (INT_MIN<group[ix] && group[ix]<INT_MAX){
                grId.insert( std::pair<int,int>(group[ix],grId.size()));
            }
        }
        if (grId.size()==0) return result;
        vector<vector<float> > grpIx;
        vector<vector<float> > grpVal;
        grpIx.resize(grId.size());
        grpVal.resize(grId.size());
        for (unsigned ix=0; ix<din.size(); ++ix){
            int id=grId[group[ix]];
            if (INT_MIN<id && id<INT_MAX){
                if (isfinite(din[ix])) {
                    grpIx[id].push_back(ix);
                    grpVal[id].push_back(din[ix]);
                }
            }
        }
        for (unsigned id=0; id<grpIx.size(); ++id){
            if (ops==0){//Neutralize
                float avr = utils_cflows::mean(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    result[ix] = grpVal[id][iz]-avr;
                }
            }
            if (ops==1){//zscore
                float avr = utils_cflows::mean(grpVal[id]);
                float std = utils_cflows::stdDev(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    if (std>1e-8) result[ix] = (grpVal[id][iz]-avr)/std;
                }
            }
            if (ops==2){//ts_rank
                vector<float> tmp = utils_cflows::ts_rank(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    result[ix] = tmp[iz];
                }
            }
            if (ops==3){//ts_rank & ts_demean
                vector<float> tmp = utils_cflows::ts_rank(grpVal[id]);
                float avr  = utils_cflows::mean(tmp);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    result[ix] = tmp[iz]-avr;
                }
            }
            if (ops==4){//intensity
                float maxVal  = utils_cflows::max(grpVal[id]);
                float minVal  = utils_cflows::min(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    if ((maxVal-minVal)>1e-8) result[ix] = (grpVal[id][iz]-minVal)/(maxVal-minVal);
                }
            }
            if (ops==5){//intensity & ts_demean
                float maxVal  = utils_cflows::max(grpVal[id]);
                float minVal  = utils_cflows::min(grpVal[id]);
                float avr  = utils_cflows::mean(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    if ((maxVal-minVal)>1e-8) result[ix] = (grpVal[id][iz]-avr)/(maxVal-minVal);
                }
            }
        }
        return result;
    }
    
    vector<float> utils_cflows::group_zscore(vector<float> &din, vector<long int> &group) {
        vector<float> result(din.size(),NAN);
        if (din.size()!=group.size()) return result;
        map<int,int> grId;
        for (unsigned ix=0; ix<group.size(); ++ix){
            if (INT_MIN<group[ix] && group[ix]<INT_MAX){
                grId.insert( std::pair<int,int>(group[ix],grId.size()));
            }
        }
        if (grId.size()==0) return result;
        vector<vector<float> > grpIx;
        vector<vector<float> > grpVal;
        grpIx.resize(grId.size());
        grpVal.resize(grId.size());
        for (unsigned ix=0; ix<din.size(); ++ix){
            int id=grId[group[ix]];
            if (INT_MIN<id && id<INT_MAX){
                if (isfinite(din[ix])) {
                    grpIx[id].push_back(ix);
                    grpVal[id].push_back(din[ix]);
                }
            }
        }
        for (unsigned id=0; id<grpIx.size(); ++id){
            //zscore
                float avr = utils_cflows::mean(grpVal[id]);
                float std = utils_cflows::stdDev(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    if (std>1e-8) result[ix] = (grpVal[id][iz]-avr)/std;
                }
     
        }
        return result;
    }
	
	vector<float> utils_cflows::group_std(vector<float> &din, vector<long int> &group) {
        vector<float> result(din.size(),NAN);
        if (din.size()!=group.size()) return result;
        map<int,int> grId;
        for (unsigned ix=0; ix<group.size(); ++ix){
            if (INT_MIN<group[ix] && group[ix]<INT_MAX){
                grId.insert( std::pair<int,int>(group[ix],grId.size()));
            }
        }
        if (grId.size()==0) return result;
        vector<vector<float> > grpIx;
        vector<vector<float> > grpVal;
        grpIx.resize(grId.size());
        grpVal.resize(grId.size());
        for (unsigned ix=0; ix<din.size(); ++ix){
            int id=grId[group[ix]];
            if (INT_MIN<id && id<INT_MAX){
                if (isfinite(din[ix])) {
                    grpIx[id].push_back(ix);
                    grpVal[id].push_back(din[ix]);
                }
            }
        }
        for (unsigned id=0; id<grpIx.size(); ++id){
            //zscore
                // float avr = utils_cflows::mean(grpVal[id]);
                float std = utils_cflows::stdDev(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    if (std>1e-8) result[ix] = std;
                }
     
        }
        return result;
    }
    
    vector<float> utils_cflows::group_backfill(vector<float> &din, vector<long int> &group) {
        
		vector<float> result(din);
        if (din.size()!=group.size()) return result;
        map<int,int> grId;
        for (unsigned ix=0; ix<group.size(); ++ix){
            if (INT_MIN<group[ix] && group[ix]<INT_MAX){
                grId.insert( std::pair<int,int>(group[ix],grId.size()));
            }
        }
        if (grId.size()==0) return result;
		vector<float> gmean(grId.size(),NAN);
        vector<vector<float> > grpIx;
        vector<vector<float> > grpVal;
        grpIx.resize(grId.size());
        grpVal.resize(grId.size());
        for (unsigned ix=0; ix<din.size(); ++ix){
            int id=grId[group[ix]];
            if (INT_MIN<id && id<INT_MAX){
                if (isfinite(din[ix])) {
                    grpIx[id].push_back(ix);
                    grpVal[id].push_back(din[ix]);
                }
            }
        }
        for (unsigned id=0; id<grpIx.size(); ++id){
                gmean[id] = utils_cflows::mean(grpVal[id]);
        }
		for (unsigned ix=0; ix<din.size(); ++ix){
			if (!isfinite(din[ix])) result[ix]=gmean[group[ix]];
		}
		
        return result;
    }
	vector<float> utils_cflows::group_mean(vector<float> &din, vector<long int> &group) {
        
		vector<float> result(din.size(),NAN);
        if (din.size()!=group.size()) return result;
        map<int,int> grId;
        for (unsigned ix=0; ix<group.size(); ++ix){
            if (INT_MIN<group[ix] && group[ix]<INT_MAX){
                grId.insert( std::pair<int,int>(group[ix],grId.size()));
            }
        }
        if (grId.size()==0) return result;
        vector<vector<float> > grpIx;
        vector<vector<float> > grpVal;
        grpIx.resize(grId.size());
        grpVal.resize(grId.size());
        for (unsigned ix=0; ix<din.size(); ++ix){
            int id=grId[group[ix]];
            if (INT_MIN<id && id<INT_MAX){
                if (isfinite(din[ix])) {
                    grpIx[id].push_back(ix);
                    grpVal[id].push_back(din[ix]);
                }
            }
        }
        for (unsigned id=0; id<grpIx.size(); ++id){
            //sum
                
                float avr = utils_cflows::mean(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    result[ix] = avr;
                }
     
        }
        return result;
    }
    vector<float> utils_cflows::group_sum(vector<float> &din, vector<long int> &group) {
        vector<float> result(din.size(),NAN);
        if (din.size()!=group.size()) return result;
        map<int,int> grId;
        for (unsigned ix=0; ix<group.size(); ++ix){
            if (INT_MIN<group[ix] && group[ix]<INT_MAX){
                grId.insert( std::pair<int,int>(group[ix],grId.size()));
            }
        }
        if (grId.size()==0) return result;
        vector<vector<float> > grpIx;
        vector<vector<float> > grpVal;
        grpIx.resize(grId.size());
        grpVal.resize(grId.size());
        for (unsigned ix=0; ix<din.size(); ++ix){
            int id=grId[group[ix]];
            if (INT_MIN<id && id<INT_MAX){
                if (isfinite(din[ix])) {
                    grpIx[id].push_back(ix);
                    grpVal[id].push_back(din[ix]);
                }
            }
        }
        for (unsigned id=0; id<grpIx.size(); ++id){
            //sum
                
                float avr = utils_cflows::sum(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    result[ix] = avr;
                }
     
        }
        return result;
    }
    vector<float> utils_cflows::group_neu(vector<float> &din, vector<long int> &group) {
        vector<float> result(din.size(),NAN);
        if (din.size()!=group.size()) return result;
        map<int,int> grId;
        for (unsigned ix=0; ix<group.size(); ++ix){
            if (INT_MIN<group[ix] && group[ix]<INT_MAX){
                grId.insert( std::pair<int,int>(group[ix],grId.size()));
            }
        }
        if (grId.size()==0) return result;
        vector<vector<float> > grpIx;
        vector<vector<float> > grpVal;
        grpIx.resize(grId.size());
        grpVal.resize(grId.size());
        for (unsigned ix=0; ix<din.size(); ++ix){
            int id=grId[group[ix]];
            if (INT_MIN<id && id<INT_MAX){
                if (isfinite(din[ix])) {
                    grpIx[id].push_back(ix);
                    grpVal[id].push_back(din[ix]);
                }
            }
        }
        for (unsigned id=0; id<grpIx.size(); ++id){
            //Neutralize
                float avr = utils_cflows::mean(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    result[ix] = grpVal[id][iz]-avr;
                }
            
     
        }
        return result;
    }
        vector<float> utils_cflows::group_rank(vector<float> &din, vector<long int> &group) {
        vector<float> result(din.size(),NAN);
        if (din.size()!=group.size()) return result;
        map<int,int> grId;
        for (unsigned ix=0; ix<group.size(); ++ix){
            if (INT_MIN<group[ix] && group[ix]<INT_MAX){
                grId.insert( std::pair<int,int>(group[ix],grId.size()));
            }
        }
        if (grId.size()==0) return result;
        vector<vector<float> > grpIx;
        vector<vector<float> > grpVal;
        grpIx.resize(grId.size());
        grpVal.resize(grId.size());
        for (unsigned ix=0; ix<din.size(); ++ix){
            int id=grId[group[ix]];
            if (INT_MIN<id && id<INT_MAX){
                if (isfinite(din[ix])) {
                    grpIx[id].push_back(ix);
                    grpVal[id].push_back(din[ix]);
                }
            }
        }
        for (unsigned id=0; id<grpIx.size(); ++id){
            //ts_rank
                vector<float> tmp = utils_cflows::ts_rank(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    result[ix] = tmp[iz];
                }
     
        }
        return result;
    }
    // group normalize
    vector<float> utils_cflows::group_intensity(vector<float> &din, vector<long int> &group) {
        vector<float> result(din.size(),NAN);
        if (din.size()!=group.size()) return result;
        map<int,int> grId;
        for (unsigned ix=0; ix<group.size(); ++ix){
            if (INT_MIN<group[ix] && group[ix]<INT_MAX){
                grId.insert( std::pair<int,int>(group[ix],grId.size()));
            }
        }
        if (grId.size()==0) return result;
        vector<vector<float> > grpIx;
        vector<vector<float> > grpVal;
        grpIx.resize(grId.size());
        grpVal.resize(grId.size());
        for (unsigned ix=0; ix<din.size(); ++ix){
            int id=grId[group[ix]];
            if (INT_MIN<id && id<INT_MAX){
                if (isfinite(din[ix])) {
                    grpIx[id].push_back(ix);
                    grpVal[id].push_back(din[ix]);
                }
            }
        }
        for (unsigned id=0; id<grpIx.size(); ++id){
            //intensity
                float maxVal  = utils_cflows::max(grpVal[id]);
                float minVal  = utils_cflows::min(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    if ((maxVal-minVal)>1e-8) result[ix] = (grpVal[id][iz]-minVal)/(maxVal-minVal);
                }
     
        }
        return result;
    }
    
    vector<float> utils_cflows::group_intesitydemean(vector<float> &din, vector<long int> &group) {
        vector<float> result(din.size(),NAN);
        if (din.size()!=group.size()) return result;
        map<int,int> grId;
        for (unsigned ix=0; ix<group.size(); ++ix){
            if (INT_MIN<group[ix] && group[ix]<INT_MAX){
                grId.insert( std::pair<int,int>(group[ix],grId.size()));
            }
        }
        if (grId.size()==0) return result;
        vector<vector<float> > grpIx;
        vector<vector<float> > grpVal;
        grpIx.resize(grId.size());
        grpVal.resize(grId.size());
        for (unsigned ix=0; ix<din.size(); ++ix){
            int id=grId[group[ix]];
            if (INT_MIN<id && id<INT_MAX){
                if (isfinite(din[ix])) {
                    grpIx[id].push_back(ix);
                    grpVal[id].push_back(din[ix]);
                }
            }
        }
        for (unsigned id=0; id<grpIx.size(); ++id){
            //intensity & ts_demean
                float maxVal  = utils_cflows::max(grpVal[id]);
                float minVal  = utils_cflows::min(grpVal[id]);
                float avr  = utils_cflows::mean(grpVal[id]);
                for (unsigned iz=0; iz<grpIx[id].size(); ++iz){
                    int ix=grpIx[id][iz];
                    if ((maxVal-minVal)>1e-8) result[ix] = (grpVal[id][iz]-avr)/(maxVal-minVal);
                }
     
        }
        return result;
    }
    //scaleToBook
    vector<float> utils_cflows::scaleToBook(vector<float> &arrin, float book){
        vector<float> result(arrin);
        float total = 0.0;
        for (unsigned ix=0; ix<result.size();++ix){
            if (isfinite(result[ix])) total += fabs(result[ix]);
        }
        if (total > 1e-8){
            for (unsigned ix=0; ix<result.size();++ix){
                result[ix] *= (book/total);
            }
        }
        return result;
    }
    //scaleToBook
    vector<float> utils_cflows::ts_demean(vector<float> &arrin){
        vector<float> result(arrin);
        float avr = utils_cflows::mean (result);
        for (unsigned ix=0; ix<arrin.size();++ix){
            result[ix] -= avr;
        }
        return result;
    }
    //zscore
    vector<float> utils_cflows::ts_zscore(vector<float> &arrin){
        vector<float> result(arrin);
        float avr = utils_cflows::mean (result);
        float std = utils_cflows::stdDev (result);
        if ( std > 1e-8)
        for (unsigned ix=0; ix<arrin.size();++ix){
            result[ix] =(arrin[ix]-avr)/std;
        }
        else 
        for (unsigned ix=0; ix<arrin.size();++ix){
            result[ix] = 0.0;
        }   
       
        return result;
    }
        //intensity or normalize
    vector<float> utils_cflows::ts_normalize(vector<float> &arrin){
        vector<float> result(arrin);
		unsigned asize=arrin.size(); 
		if (asize <1 ) return result;
        float vmax = utils_cflows::max (result);
        float vmin = utils_cflows::min (result);
        if ( vmax-vmin > 1e-8)
        for (unsigned ix=0; ix<arrin.size();++ix){
            result[ix] =(arrin[ix]-vmin)/(vmax-vmin);
        }
        else {
			unsigned asize=arrin.size();
			
			for (unsigned ix=0; ix<asize;++ix){
				result[ix] = 1.0/asize;
			}   
		}
        return result;
    }
    float utils_cflows::scalarProduct(vector<float> &alpha, vector<float> &factor){
        float result = 0.0;
		unsigned asize=alpha.size(); 
        int count = 0;
        for (unsigned ix=0; ix<asize;++ix){
             if (isfinite(alpha[ix]) && isfinite(factor[ix]))
             {
                 if (count==0) result = alpha[ix]*factor[ix];
                 else result += alpha[ix]*factor[ix];
                 count +=1;
             }
			}
        return result;
    }
    // neutralize to vector 
    vector<float> utils_cflows::neutralize_vector(vector<float> &alpha, vector<float> &factor){
        vector<float> result(alpha);
        float beta = utils_cflows::scalarProduct(alpha,factor)/utils_cflows::scalarProduct(factor,factor);
        if (isfinite(beta))
        for (unsigned ii=0;ii<alpha.size();++ii)
        {
            result[ii]=alpha[ii]-factor[ii]*beta;                
        }
        else
         for (unsigned ii=0;ii<alpha.size();++ii)
        {
            result[ii]=alpha[ii];                
        }
        return result;
    }
	    // neutralize to vector 
    vector<float> utils_cflows::projection_vector(vector<float> &alpha, vector<float> &factor){
        vector<float> result(alpha);
        float beta = utils_cflows::scalarProduct(alpha,factor)/utils_cflows::scalarProduct(factor,factor);
        if (isfinite(beta))
        for (unsigned ii=0;ii<alpha.size();++ii)
        {
            result[ii]=factor[ii]*beta;                
        }
        else
         for (unsigned ii=0;ii<alpha.size();++ii)
        {
            result[ii]=alpha[ii];                
        }
        return result;
    }
	
	    // neutralize to vector 
	    // neutralize to vector 
    vector<float> utils_cflows::signpower(vector<float> &alpha, float power){
        vector<float> result(alpha);
        
        for (unsigned ii=0;ii<alpha.size();++ii)
        {
            if (alpha[ii] > 0.0)     result[ii] = pow(alpha[ii],power); 
			if (alpha[ii] < 0.0)     result[ii] = -pow(alpha[ii],power);			
        }
        
        return result;
    }
	    // rank(input) by sign, ^3
    vector<float> utils_cflows::ranksharpe(vector<float> &alpha){
        vector<float> result(alpha);
		vector<float> pos(alpha);
		vector<float> neg(alpha);
		for (unsigned ii=0;ii<alpha.size();++ii)
        {
			if (alpha[ii] > 0.0)	neg[ii]=NAN;	
			if (alpha[ii] < 0.0) 	pos[ii]=NAN;
		}
		vector<float> posrank=utils_cflows::ts_rank(pos);
		vector<float> negrank=utils_cflows::ts_rank(neg);
		float sumpos = 0.0;
		float sumneg = 0.0;
        for (unsigned ii=0;ii<alpha.size();++ii)
        {
			if (alpha[ii] > 0.0)	{result[ii]=pow(posrank[ii],3);	sumpos +=result[ii];}
			if (alpha[ii] < 0.0) 	{result[ii]=-pow(negrank[ii],3);		sumneg +=-result[ii];}
		}
		//scale back to 20e6 of each sign
		float mpos = 20e6/sumpos;
		float mneg=20e6/sumneg;
		for (unsigned ii=0;ii<alpha.size();++ii)
        {
			if (result[ii] > 0.0)	result[ii] *=mpos;
			if (result[ii] < 0.0) 	result[ii] *=mneg;
		}
        return result;
    }
	
	// rank(input) by sign,
    vector<float> utils_cflows::signrank(vector<float> &alpha){
        vector<float> result(alpha);
		vector<float> pos(alpha);
		vector<float> neg(alpha);
		for (unsigned ii=0;ii<alpha.size();++ii)
        {
			if (alpha[ii] > 0.0)	neg[ii]=NAN;	
			if (alpha[ii] < 0.0) 	pos[ii]=NAN;
		}
		vector<float> posrank=utils_cflows::ts_rank(pos);
		vector<float> negrank=utils_cflows::ts_rank(neg);
		float sumpos = 0.0;
		float sumneg = 0.0;
        for (unsigned ii=0;ii<alpha.size();++ii)
        {
			if (alpha[ii] > 0.0)	{result[ii]=posrank[ii]	;sumpos +=result[ii];}
			if (alpha[ii] < 0.0) 	{result[ii]=-negrank[ii];		sumneg +=-result[ii];}
		}
		//scale back to 20e6 of each sign
		float mpos = 20e6/sumpos;
		float mneg=20e6/sumneg;
		for (unsigned ii=0;ii<alpha.size();++ii)
        {
			if (result[ii] > 0.0)	result[ii] *=mpos;
			if (result[ii] < 0.0) 	result[ii] *=mneg;
		}
        return result;
    }
	
	
	vector<float> utils_cflows::pasteurize(vector<float> &alpha){
        vector<float> result(alpha);
		
		for (unsigned ii=0;ii<alpha.size();++ii)
		{
			if (!isfinite(alpha[ii])) result[ii]=NAN;
		}
		return result;
	}
	
	vector<float> utils_cflows::truncate(vector<float> &alpha, float maxPercent){
        vector<float> result(alpha);
		float sumpos = 0.0;
		float sumneg = 0.0;
        for (unsigned ii=0;ii<alpha.size();++ii)
        {
			if (alpha[ii] > 0.0)	{	sumpos +=alpha[ii];}
			if (alpha[ii] < 0.0) 	{		sumneg +=alpha[ii];}
		}
		float al = sumpos * maxPercent;
		float as = sumneg * maxPercent;
		for (unsigned ii=0;ii<alpha.size();++ii)
		{
			if ( isfinite(alpha[ii]) && alpha[ii]/sumpos > maxPercent) result[ii]=al;
			if ( isfinite(alpha[ii]) && alpha[ii]/sumneg > maxPercent) result[ii]=as;
		}
		return result;
	}
	
	vector<float> utils_cflows::winsorize(vector<float> &alpha, float fstd){
        vector<float> result(alpha);
		vector <float > filter;
		for (unsigned ii=0;ii<alpha.size();++ii)
		{
			if (!isnan(alpha[ii])) filter.push_back(alpha[ii]);
		}
		if (filter.size()<=10) return result;
		double m = gsl_stats_float_mean(&filter[0],1,filter.size());
		double s = gsl_stats_float_sd_with_fixed_mean(&filter[0],1,filter.size(),m);
		float upper= m+s*fstd;
		float lower = m-s*fstd;
		
		for (unsigned ii=0;ii<alpha.size();++ii)
		{
			if (!isnan(alpha[ii])) 
			{
				if (alpha[ii]>upper) result[ii]=upper;
				if (alpha[ii]<lower) result[ii]=lower;
			}
		}
		return result;
	}
    //reduce tvr
    vector<float> utils_cflows::tvr(vector<float> &tdayAlpha, vector<float> &ydayAlpha, float thres, float error){
        vector<float> histAlpha = utils_cflows::ts_demean(ydayAlpha);
        histAlpha = utils_cflows::scaleToBook(ydayAlpha,1.0);
        vector<float> alpha = utils_cflows::ts_demean(tdayAlpha);
        alpha = utils_cflows::scaleToBook(tdayAlpha,1.0);
        
        float curr_tvr = 0.0;
        for (unsigned ix=0; ix<alpha.size(); ++ix){
            if (!isfinite(alpha[ix]) && !isfinite(histAlpha[ix])) continue;
            else if (!isfinite(histAlpha[ix])) curr_tvr += fabs(alpha[ix]-0.0);
            else if (!isfinite(alpha[ix])) curr_tvr += fabs(0.0-histAlpha[ix]);
            else curr_tvr += fabs(alpha[ix]-histAlpha[ix]);
        }
        //cout<<curr_tvr<<"|"<<thres<<endl;
        if (curr_tvr<=thres) return alpha;
        else {
            vector<float> result(alpha);
            float ratio = thres/curr_tvr;
            for (unsigned ix=0; ix<result.size(); ++ix){
                if (!isfinite(result[ix]) && !isfinite(histAlpha[ix])) continue;
                else if (!isfinite(result[ix])) result[ix] = histAlpha[ix] + ratio*(0.0-histAlpha[ix]);
                else if (!isfinite(histAlpha[ix])) result[ix] = 0.0 + ratio*(result[ix]-0.0);
                else result[ix] = histAlpha[ix] + ratio*(result[ix]-histAlpha[ix]);
            }
            int cnt=0;
            result = utils_cflows::ts_demean(result);
            result = utils_cflows::scaleToBook(result,1.0);
            for (unsigned ix=0; ix<result.size(); ++ix){
                if (!isfinite(result[ix]) && !isfinite(histAlpha[ix])) continue;
                else if (!isfinite(histAlpha[ix])) curr_tvr += fabs(result[ix]-0.0);
                else if (!isfinite(result[ix])) curr_tvr += fabs(0.0-histAlpha[ix]);
                else curr_tvr += fabs(result[ix]-histAlpha[ix]);
            }
            
            while ((fabs(curr_tvr - thres)>error) && cnt<200){
                ratio = thres/curr_tvr;
                for (unsigned ix=0; ix<result.size(); ++ix){
                    if (!isfinite(result[ix]) && !isfinite(histAlpha[ix])) continue;
                    else if (!isfinite(result[ix])) result[ix] = histAlpha[ix] + ratio*(0.0-histAlpha[ix]);
                    else if (!isfinite(histAlpha[ix])) result[ix] = 0.0 + ratio*(result[ix]-0.0);
                    else result[ix] = histAlpha[ix] + ratio*(result[ix]-histAlpha[ix]);
                }
                curr_tvr = 0.0;
                result = utils_cflows::ts_demean(result);
                result = utils_cflows::scaleToBook(result,1.0);
                for (unsigned ix=0; ix<result.size(); ++ix){
                    if (!isfinite(result[ix]) && !isfinite(histAlpha[ix])) continue;
                    else if (!isfinite(histAlpha[ix])) curr_tvr += fabs(result[ix]-0.0);
                    else if (!isfinite(result[ix])) curr_tvr += fabs(0.0-histAlpha[ix]);
                    else curr_tvr += fabs(result[ix]-histAlpha[ix]);
                }
                cnt++;
                //cout<<cnt<<" | "<<ratio<<" | "<<curr_tvr<<endl;
            }
            
            return result;
        }
    }
    //Regression
    vector<float> utils_cflows::regress(vector<float> &ydata, vector<vector<float> > &xdata){
        unsigned row = ydata.size();
        unsigned col = xdata[0].size();
        vector<float> result(col,NAN);
        gsl_vector *y; // observed data
        gsl_matrix *X; // data used to predict 
        gsl_vector *coef; // the coefficients
        gsl_matrix *cov;
        
        X = gsl_matrix_alloc(row, col); // this is an input
        y = gsl_vector_alloc(row); //this is an input

        coef = gsl_vector_alloc(col); //this is an output
        cov = gsl_matrix_alloc(col, col); //this is an output
        for (unsigned ir=0; ir<row; ++ir){
            gsl_vector_set(y, ir, ydata[ir]);
            for (unsigned ic=0; ic<col; ++ic){
                gsl_matrix_set(X, ir, ic, xdata[ir][ic]);
            }
        }
        double chisq;
        // allocate temporary work space for gsl 
        gsl_multifit_linear_workspace *work;
        work = gsl_multifit_linear_alloc(row, col);

        // now do the fit
        gsl_multifit_linear (X, y, coef, cov, &chisq, work);

        for (unsigned ic=0; ic<col; ++ic){
            result[ic] = gsl_vector_get(coef, ic);
        }        
        gsl_matrix_free(X);
        gsl_matrix_free(cov);
        gsl_vector_free(y);
        gsl_vector_free(coef);
        
        return result;
    }
    //Timeseries functions
    float utils_cflows::ts_function(vector<float> &data, int window, int ops){
        float result = NAN;
        if ((int) data.size()<window) return NAN;
        if (ops==0){//data: 
            result = data[data.size()-1];
        }
       return result;

    }
	
	  // Event Day X is when data1 is maximum over last longdays, alpha value is defined as value of  data2 over days X +- shortdays , alpha = data2[di-delay-ts_argmax-shortdays][ii], shortdays can be negative and be   checked for sure not bias; data1 and data2 shoulb be same lenght
    float utils_cflows::eve_max(vector<float> &data, vector<float> &value, int shortdays){
        float result = NAN;
		if (data.size()!= value.size()) return result;
		
		float tmax=  (arg_max(data));
		if (!isfinite(tmax)) return result;
		int ts_max= int(tmax);
		int asize=data.size();
        if ( asize-1-ts_max-shortdays >=0 && asize-1-ts_max-shortdays <= asize-1) 
			result = value[asize-1-ts_max-shortdays];

		return result;

    }
		  // Event Day X is when data1 is minium over last longdays, alpha value is defined as value of  data2 over days X +- shortdays , alpha = data2[di-delay-ts_argmax-shortdays][ii], shortdays can be negative and be   checked for sure not bias; data1 and data2 shoulb be same lenght
    float utils_cflows::eve_min(vector<float> &data, vector<float> &value, int shortdays){
        float result = NAN;
		if (data.size()!= value.size()) return result;
		
		float tmin=  (arg_min(data));
		if (!isfinite(tmin)) return result;
		int ts_max= int(tmin);
		int asize=data.size();
        if ( asize-1-ts_max-shortdays >=0 && asize-1-ts_max-shortdays <= asize-1) 
			result = value[asize-1-ts_max-shortdays];

		return result;

    }
	// Event Day X is when  fabs(delta data1)  is maximum
	  float utils_cflows::eve_delta_max(vector<float> &data, vector<float> &value, int shortdays){
        float result = NAN;
		if (data.size()!= value.size()) return result;
		vector<float> deltadata(data.size(),NAN);
		for (unsigned ii=1;ii<data.size();ii++)
		{
			deltadata[ii]= fabs(data[ii]-data[ii-1]);
		}
		float tmax=  (arg_max(deltadata));
		if (!isfinite(tmax)) return result;
		int ts_max= int(tmax);
		int asize=data.size();
        if ( asize-1-ts_max-shortdays >=0 && asize-1-ts_max-shortdays <= asize-1) 
			result = value[asize-1-ts_max-shortdays];

		return result;

    }
	
	// Event Day X is when  fabs(data - max_data)  is maximum
	  float utils_cflows::eve_highest_max(vector<float> &data, vector<float> &value, int shortdays){
        float result = NAN;
		if (data.size()!= value.size()) return result;
		vector<float> deltadata(data.size(),NAN);
		float maxvalue=  (utils_cflows::mean(data));
		for (unsigned ii=0;ii<data.size();ii++)
		{
			deltadata[ii]= fabs(data[ii]-maxvalue);
		}
		float tmax=  (arg_max(deltadata));
		if (!isfinite(tmax)) return result;
		int ts_max= int(tmax);
		int asize=data.size();
        if ( asize-1-ts_max-shortdays >=0 && asize-1-ts_max-shortdays <= asize-1) 
			result = value[asize-1-ts_max-shortdays];

		return result;

    }
	
		// # during long day, when tsmax and tsmin over longdays occurt at the same period during shortdays, it will indicade U-turn in sentiments i, investors are either turining from bullish to bearish or vice-versa, alpha = tsmean (tsmin,tsmax) 
	 float utils_cflows::eve_Uturn(vector<float> &data, vector<float> &value, int shortdays){
		float result = NAN;
		float longmax= (arg_max(data));
		if (!isfinite(longmax)) return result;
		vector<float> shortdata(shortdays,NAN);
		unsigned asize = data.size();
		if (asize  < shortdays) return result;
		for (unsigned ii=0;ii<shortdays;ii++)
		{
			shortdata[ii]= data[asize-1-(shortdays-1)+ii];
		}
		float shortmax = (arg_max(shortdata));
		if (longmax==shortmax)
		{
			float longmin=  (arg_min(data));
			float shortmin = (arg_min(shortdata));
			if (!isfinite(longmin)) return result; 
			if (longmin==shortmin)
			{
				vector<float> uvalue;
				int maxind= int(shortmax);
				int minind= int(shortmin);
				if (maxind==minind) return result;
				int ssize= shortdata.size();
				if (maxind > minind)
				{
					for (int ii=minind;ii<maxind+1;ii++)
					{
						uvalue.push_back(shortdata[ssize-1-ii]);
					}
				}
				else 
					for (int ii=maxind;ii<minind+1;ii++)
					{
						uvalue.push_back(shortdata[ssize-1-ii]);
					}
				result = mean(uvalue);
			}
		}
		

		return result;

    }
	
		// Event Day X when data is lastly increase or decrease in consecutive period day 
	 float utils_cflows::eve_decreasing_sorted(vector<float> &data, vector<float> &value, int period, int shortdays){
        float result = NAN;
		if (data.size()!= value.size()) return result;
		int asize=data.size();
        if (asize < period || asize < shortdays)
            return result;
		float index = NAN;
		for (unsigned ii=asize-1;ii>period;ii--)
		{	bool consecutive = true;
			for (int i=0;i<period;i++)
			{
				if (data[ii-i]>data[ii-i-1]) 
				{
					consecutive = false;
					break;
				}
			}
			if (consecutive) 
			{
				index = ii;
				break;
			}
			
		}
		if (!isfinite(index)) return result;
		int ts_ind= int(index);
		if ( ts_ind-shortdays >=0 && ts_ind-shortdays <= asize-1) 
			result = value[ts_ind-shortdays];
            // result = ts_ind-shortdays;

		return result;

    }
	
		// Event Day X when data is lastly increase or decrease in consecutive period+1 day 
	 float utils_cflows::eve_increasing_sorted(vector<float> &data, vector<float> &value, int period, int shortdays){
       float result = NAN;
		if (data.size()!= value.size()) return result;
		int asize=data.size();
        if (asize < period || asize < shortdays)
            return result;
		float index = NAN;
		for (unsigned ii=asize-1;ii>period;ii--)
		{	bool consecutive = true;
			for (int i=0;i<period;i++)
			{
				if (data[ii-i]<data[ii-i-1]) 
				{
					consecutive = false;
					break;
				}
			}
			if (consecutive) 			
			{
				index = ii;
				break;
			}
			
		}
		if (!isfinite(index)) return result;
		int ts_ind= int(index);
		if ( ts_ind-shortdays >=0 && ts_ind-shortdays <= asize-1) 
			result = value[ts_ind-shortdays];
		
		return result;

    }
	
	
		    //#If triggerExitExp > 0, alpha = nan; else if triggerTradeExp > 0, alpha = alpha expresion ; else, alpha = previousAlpha
    vector<float> utils_cflows::trade_when(vector<float> &triggerTrade, vector<float> &alpha, vector<float> &previousAlpha, vector<float> &triggerExit){
        vector<float> result(alpha);
      
         for (unsigned ii=0;ii<alpha.size();++ii)
        {
			if (triggerExit[ii] > 0.0 )
				result[ii]=NAN;   
			else {
				if (triggerTrade[ii] > 0.0)
					result[ii]=alpha[ii];
				else
					result[ii]=previousAlpha[ii];
				
			}
        }	
        return result;
    }
	// # keep(x, f, period = 5)
 
// # This operator outputs value x when f changes and continues to do that for “period” days after f stopped changing. After “period” days since last change of f, NaN is output. This can be expressed as the below code:
// # D = days_from_last_change(f); u = trade_when(D <  period, v, D > period); u
 
// # Example:
// # keep(sales / assets, sign(ts_delta(close, 252)), period = 63)
	float utils_cflows::keep(float alpha, float previousAlpha, vector<float> &data, int period){
        float result=NAN;
		int triggerTrade= 0;
		int  triggerExit=0;
        int D = int ( utils_cflows::day_from_last_change(data, 2) );
		if (D > period)
			triggerExit=1;
		if (D < period) 
			triggerTrade=1;
		
			if (triggerExit > 0 )
				result=NAN;   
			else {
				if (triggerTrade > 0)
					result=alpha;
				else
					result=previousAlpha;
				
			}
        	
        return result;
    }
	
	
	int utils_cflows::day_from_last_change(vector<float> &data,  int type){
        float result=NAN;
        int cnt = 1;
		int asize=data.size();
        for (unsigned ii=asize-1;ii>0;--ii)
        {
            if (fabs(data[ii]-data[ii-1]) > 0.0)
				break;
			else
				cnt+=1;
        }
        if (cnt==asize)
		{
			if (type==1)
				result=NAN;
			if (type==2)
				result=cnt;
		}
        return result;
    }
	
	float utils_cflows::last_diff_value(vector<float> &data,  int type){
        float result=NAN;
        int cnt = 1;
		int asize=data.size();
        for (unsigned ii=asize-1;ii>0;--ii)
        {
            if (fabs(data[ii]-data[ii-1]) > 0.0)
			{ 
			result=data[ii-1];
			break;
			}
			else
				cnt+=1;
        }
        if (cnt==asize) 
		{
			if (type==1)
				result=NAN;
			if (type==2)
				result=data[-1];
		}
        return result;
    }
	// alpha=(alpha[di]+alpha[di-1]*(days-1)/days+...)/(1+(days-1)/days+...1/days)
	float utils_cflows::decay(vector<float> &data, bool dense){
        float result=NAN;
		int asize=data.size();
		float sumf=0.0;
		float value=0.0;
		int cnt = 0;
        for (unsigned ii=asize-1;ii>=0;--ii)
        {
            if (isfinite(data[ii]) )
			{ 
				value+=data[ii]*(ii+1)/asize;
				sumf+=(ii+1)/asize;
				cnt +=1;
			}
            else{
                if (dense)
                {           value+=0.;
                            sumf+=1./(asize-ii);
                }
                
            }
			
        }
		if (cnt > 0)
			result= value/sumf;
       
        return result;
    }
	// #factor > 1 , decay very fast, 
// # TS_Decay_Exp_Window (x, d, factor = f) = (x[date] + x[date - 1] * f + … + x[date – (d - 1)] * (f ^ (d – 1))) / (1 + f + … + f ^ (d - 1))
	float utils_cflows::decay_exp(vector<float> &data, float factor){
        float result=NAN;
		int asize=data.size();
		float sumf=0.0;
		float value=0.0;
		int cnt = 0;
        for (unsigned ii=asize-1;ii>=0;--ii)
        {
            if (isfinite(data[ii]) )
			{ 
				value+=data[ii]*pow(factor,asize-(ii+1));
				sumf+=pow(factor,asize-(ii+1));
				cnt +=1;
			}
			
        }
		if (cnt > 0)
			result= value/sumf;
       
        return result;
    }

	
}
