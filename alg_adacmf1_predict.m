function [A,B]=alg_adacmf1_predict(Y,A,B,Sd,St,lambda_l,lambda_d,lambda_t,num_iter,W)
%alg_cmf_predict is a helper function of CMF that executes the alternating
%least squares method to obtain the solution. 
    
    K = size(A,2);
    lambda_d_Sd = lambda_d*Sd;
    lambda_t_St = lambda_t*St;
    lambda_l_eye_K = lambda_l*eye(K);

    if nargin < 10
        
        
%     opts.tol = 1e-5;
%     opts.maxit = 500;
%     opts.print = 1;
%     
%     
%     U1 = zeros(size(A));
%     V1 = zeros(size(B));
%     Lam = zeros(size(A));
%     pai = zeros(size(B));
% %判断投影是否为满秩
%     Pomega=Y-A*B';
% 
%     m1=445;
%     n1=664;
% 
%     beta1=0.3;
% %     beta1=0.01;
%     af=0.4;
%     gamma=0.3;
% 
% L = length(Pomega);
% % Zfull = (L/(m1*n1) > 0.2 ) || k > .02*min(m1,n1) || m1*n1 < 5e5;
% Zfull = (L/(m1*n1) > 0.2 ) || m1*n1 < 5e5;
%    for iter = 1:num_iter
%       
%     % updating variables A, U1 and Lam
% %       gX = af*U1 - Lam-lambda_d_Sd*A;
% %       gX = af*U1 - Lam;
% %       gX =Lam+lambda_d_Sd*A;
% % gX = beta1*U1 - Lam;
% gX = lambda_l*U1 + Lam+lambda_d_Sd*A;
%     if Zfull    
%        A=(Y*B+gX)/(B'*B + lambda_l_eye_K+lambda_d*A'*A);
% %       A=(Y*B+gX)/(B'*B + lambda_l_eye_K);
%     else
%         
%         A=(B+Y*(B*B')+gX)/(B'*B + lambda_l_eye_K+lambda_d*A'*A);
% %   A=(B+Y*(B*B')+gX)/(B'*B + lambda_l_eye_K);
%   AtA = A'*A;
%     end
% 
%         U1= max(0, A);
%            
%     % updating variables B, V1 and pai
%     
% %
%     if Zfull
% % B =(Y'*A+lambda_l*V1 - pai -lambda_t_St*B) / (A'*A + lambda_l_eye_K+lambda_t*B'*B);
% B =(Y'*A+lambda_l*V1 + pai +lambda_t_St*B) / (A'*A + lambda_l_eye_K);
%     else
% %  B = (Y'*A+Y'*(A*A')+lambda_l*V1 - pai -lambda_t_St*B) / (A'*A + lambda_l_eye_K+lambda_t*B'*B);
%  B = (Y'*A+Y'*(A*A')+lambda_l*V1 + pai +lambda_t_St*B) / (A'*A + lambda_l_eye_K);
%  
%     end  
%      BtB = B'*B;
%     V1= max(0, B + pai/beta1);    
%     pai = pai + gamma*beta1*(B-V1);
%     
%  
% 
%     % updating variable Y
%     if Zfull   
%         Y = A*B'; 
%         Res = Y-A*B'; 
%     else
%         Y=A*B'+Res;
%     end 
%    
%         end
%     end
%     
% end     
        
        

    
    
 





        
        AtA = A'*A;
        BtB = B'*B;
        for z=1:num_iter
%             A = (Y*B + lambda_d_Sd*A)  / (BtB + lambda_l_eye_K + lambda_d*(AtA));
            
    A = A .* (2 * Y * B' + lambda_d_Sd*A) ./ max(A * (B * B') + Y * (Y' * A), 1e-10);
            AtA = A'*A;
%             B = (Y'*A + lambda_t_St*B) / (AtA + lambda_l_eye_K + lambda_t*(BtB));
               B= B .* (2 * A' * Y + lambda_t_St*B) ./ max(A' * A * B + B, 1e-10);
            BtB = B'*B;
        end
        
    else
        H = W .* Y;
        for z=1:num_iter
            A_old = A;
            HB_plus_lambda_d_Sd_A_old = H*B + lambda_d_Sd*A_old;
            lambda_l_eye_k_plus_lambda_d_A_oldt_A_old = lambda_l_eye_K + lambda_d*(A_old'*A_old);
            for a=1:size(A,1)
                A(a,:) = HB_plus_lambda_d_Sd_A_old(a,:) / (B'*diag(W(a,:))*B + lambda_l_eye_k_plus_lambda_d_A_oldt_A_old);
            end
            B_old = B;
            HtA_plus_lambda_t_St_B_old = H'*A + lambda_t_St*B_old;
            lambda_l_eye_k_plus_lambda_t_B_oldt_B_old = lambda_l_eye_K + lambda_t*(B_old'*B_old);
            for b=1:size(B,1)
                B(b,:) = HtA_plus_lambda_t_St_B_old(b,:) / (A'*diag(W(:,b))*A + lambda_l_eye_k_plus_lambda_t_B_oldt_B_old);
            end

%             % for readability...
%             A_old = A;
%             lambda_d_A_oldt_A_old = lambda_d*(A_old'*A_old);
%             for a=1:size(A,1)
%                 A(a,:) = (H(a,:)*B + lambda_d_Sd(a,:)*A_old) / (B'*B + lambda_l_eye_k + lambda_d_A_oldt_A_old);
%             end
%             B_old = B;
%             lambda_t_B_oldt_B_old = lambda_t*(B_old'*B_old);
%             for b=1:size(B,1)
%                 B(b,:) = (H(:,b)'*A + lambda_t_St(b,:)*B_old) / (A'*A + lambda_l_eye_k + lambda_t_B_oldt_B_old);
%             end
        end
    end
    
end