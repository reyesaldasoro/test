clear all
close all

%%

if strcmp(filesep,'/')
    cd ('/Users/constantino-carlos.reyes-aldasoro/Documents/GitHub/SGUL_Knees');
    dir0 = dir('DATA/Trial/*.*');

else
    cd ('C:\Users\sbbk034\OneDrive - City, University of London\Acad\Research\SGUL_Knees');
    dir0 = dir('Data\*.*');

end

dir1 = dir0(~[dir0.isdir]);
%%
for k=1:10
    
    figure(k)
    currentKnee         = imread(strcat(dir1(k).folder,filesep,dir1(k).name));
    [rows,cols,levs]    = size(currentKnee);
    %orientedKnee        = orientKnee(currentKnee);
    % maxD= max(currentKnee(:));
    % imagesc(currentKnee)

    %
    try
        [intensityFemur,labelFemur,labelMatrix1] = segmentFemur_sam (currentKnee);
        % %[masks1,scores1]    = imsegsam(imfilter(currentKnee(1:end,1:1:end,:),ones(3)/9,'replicate'),ScoreThreshold=0.2);
        % %labelMatrix5        = labelmatrix(masks1);
        % %imagesc(labelMatrix5)
        labelFemurs{k}          = labelFemur;
        intensityFemurs{k}      = intensityFemur;
        subplot(131)
        imagesc(currentKnee)

        subplot(132)
        imagesc(labelMatrix1)
        subplot(133)
        imagesc(intensityFemur)
        catchc
        disp(k);
    end
    % %imagesc(intensityFemur)
    % subplot(222)
    % plot(sum(currentKnee(:,:,1)<0.1*maxD,1))
    % subplot(224)
    % plot(sum(currentKnee(:,:,1)<0.1*maxD,2))
 colormap bone
end
%%

% Calibration parameters
% Case ref Femur shaft width mm
% 001 25
% 002 29
% 003 34
% 004 30
% 005 36
% 006 32
% 016 35
% 018 33
% C001 34
% C004 26

calibrationParameters = [25 29 34 30 36 32 35 33 34 26];



for k=1:10
    
    try
         [tracingLines_0,tracingLines_3,measurements_mm] = detectBoneEdges (intensityFemurs{k},labelFemurs{k},calibrationParameters(k));
%        [tracingLines_1,tracingLines_2] = detectKneePoints (intensityFemurs{k},labelFemurs{k});
        figure(k+10)
        imagesc(imdilate(tracingLines_0,ones(5)))
        colormap bone
        all_measurements(k,:) = measurements_mm;
        %filename = strcat('Postprocessing_case_',num2str(k),'.png');
        %print('-dpng',filename)
    catch
        disp(k)
    end

end







%%
% Quality control if the image is more than 40 background (zeros), discard
propBackground      = sum(sum(currentKnee(:,:,1)==0))/rows/cols;

if propBackground>0.60
    disp('Large portion of the image is background, discard')
    imagesc([currentKnee(:,:,1) maxValue*uint8(currentKnee(:,:,1)==0)]);colorbar
else
    % Standardise the size of the images all to be 1000 rows

    currentKnee_0       = imresize(currentKnee(:,:,1),1000/rows);
    currentKnee_1       = medfilt2(currentKnee_0,[5 5]);
    maxValue            = max(currentKnee_1(:));

    % Detect and remove border Due to collimator, ANYTHING that touches borders
    % This keeps anything that is inside bones (and sometimes the labels L R)
    maskBackground_0    = currentKnee_1>(0.97*maxValue);
    maskBackground_1    = imdilate(maskBackground_0,ones(20));
    maskBackground_1L   = bwlabel(maskBackground_1);
    maskBackground_1P   = regionprops(maskBackground_1L,'area','BoundingBox','Extrema','MaxFeretProperties');
    maskBackground_1P2  = reshape([maskBackground_1P.BoundingBox],[4 numel([maskBackground_1P.BoundingBox])/4])';
    maskZeros           = imdilate(currentKnee_0==0,ones(10));

    maskLT              = ismember(maskBackground_1L,find([min(maskBackground_1P2,[],2)]<1));
    maskRows            = ismember(maskBackground_1L,find(sum(maskBackground_1P2(:,[2 4]),2)>=(rows)));
    maskCols            = ismember(maskBackground_1L,find(sum(maskBackground_1P2(:,[1 3]),2)>=(cols)));

    maskBackground_2    = (maskLT|maskRows|maskCols);
    %imagesc(maskBackground_1L)

    currentKnee_2       = uint8(1-maskBackground_2).*currentKnee_1;
    currentKnee_3       = adapthisteq(currentKnee_2);

    %imagesc([currentKnee_2 currentKnee_3]);colorbar
    %currentKnee_1(currentKnee_1>249)=0;

    % Detect and remove annotations (R, L, XF, LM, LC)
    %imagesc([currentKnee_2 maxValue*uint8(currentKnee_3>(qq*maxValue))]);colorbar
    %imagesc(currentKnee_2>(qq*maxValue))
    % Detect bones

    % Rotate and flip so that the patella is always in the same side and the
    % femur is vertical

    % Obtain edges to detect the points of interest. Edges depend on the size
    % and resolution of image
    meanValue           = mean(currentKnee_2(:));

    kneeEdges           = edge(currentKnee_2,"canny",[],8);
    kneeEdges_1         = kneeEdges.*(1-maskZeros).*(1-imdilate(maskBackground_2,ones(3)));
    kneeEdges_1L         = bwlabel(kneeEdges_1);
    kneeEdges_1P         =regionprops(kneeEdges_1L,currentKnee_2,'area','MeanIntensity');
    % remove edges due to borders of the image or small regions
    kneeEdges_2         = ismember(kneeEdges_1L,find([kneeEdges_1P.MeanIntensity]>meanValue));
    kneeEdges_3         = ismember(kneeEdges_1L,find([kneeEdges_1P.Area]>200));
    kneeEdges_4         = kneeEdges_3&kneeEdges_2&kneeEdges_1;
    kneeEdges_4(1:20,:)=0;
    kneeEdges_4(:,1:20)=0;
    kneeEdges_4a          = kneeEdges_4;

    % For rotation, remove bottom half of the image
    kneeEdges_4(600:end,:)=0;

    %imagesc(kneeEdges+kneeEdges_2)
    %[maxValue meanValue]
    %imagesc([currentKnee_2 0.15*maxValue*uint8(3*kneeEdges_1+2*kneeEdges_2+kneeEdges_3)]);colorbar
    %imagesc([currentKnee_2 maxValue*uint8(currentKnee(:,:,1)==0)]);colorbar

    % Find strongest angle due to Femur
    [H,T,R]             = hough(kneeEdges_4);
    P                   = houghpeaks(H,1);

    currentKnee_3       = imrotate(currentKnee_2,T(P(:,2)));
    %kneeEdges_3r        = imrotate(kneeEdges_3,T(P(:,2)));
    kneeEdges_4r        = imrotate(kneeEdges_4a,T(P(:,2)));

    % With rotation of femur, find again the angles which should show if
    % the knee is pointing to the right or left
    [H4,T4,R4]          = hough(imdilate(kneeEdges_4r,ones(3)));
    P4                  = houghpeaks(H4,6);

    secondaryAngles     = sort(T4(P4(:,2)));
    [q1,q2]             = max(abs(secondaryAngles([1 end])));

    if q2==1
        % flip the knee
        currentKnee_5   = currentKnee_3(:,end:-1:1);
        kneeEdges_5     = kneeEdges_4r(:,end:-1:1);
        %kneeEdges_5r    = kneeEdges_4r(:,end:-1:1);
    else
        % DO NOT flip the knee
        currentKnee_5   = currentKnee_3;
        kneeEdges_5     = kneeEdges_4r;
        %kneeEdges_5r    = kneeEdges_4r;
    end

    %disp([secondaryAngles q2])

    marginalEdges       = sum(imdilate(kneeEdges_5,ones(5)));
    [q1,q2]             = max(marginalEdges);
    [y,x,w,p]           = findpeaks(marginalEdges,'MinPeakProminence',q1/2);
    
    q3=x(end);

    %disp(T4(P4(:,2)))

    
    subplot(231)
    imagesc(currentKnee)

    subplot(234)
    labelFemurs=zeros(size(currentKnee_5));
    labelFemurs(:,q3-5:q3+5)=1;
    imagesc(currentKnee_5.*uint8(1-labelFemurs))


    subplot(233)
    imagesc(imdilate(kneeEdges_5,ones(5))+(labelFemurs))
    % imshow(H4,[],'XData',T4,'YData',R4,'InitialMagnification','fit');
    % xlabel('\theta'), ylabel('\rho');
    % axis on, axis normal, hold on;
    % plot(T4(P4(:,2)),R4(P4(:,1)),'s','color','white');

    subplot(236)
    hold off
    plot(marginalEdges)
    hold on
    plot(x,y,'ro')
    grid on
    axis tight



    subplot(232)
    %
      hold off
    % bone
    startBone           = find(currentKnee_5(:,q3),1);
    profileBone         = double(max(currentKnee_5(startBone+100:startBone+200,:)));
    [q1,q2]             = max(profileBone);
    [yb,xb,wb,pb]           = findpeaks(profileBone,'MinPeakHeight',0.5*q1,'SortStr','ascend');
    
    %plot(mean(currentKnee_5(startBone:startBone+100,:)));axis tight;grid on
    plot(profileBone);axis tight;grid on
    hold on
    plot(xb(end-1:end),yb(end-1:end),'ro')
%

    subplot(235)
    plot(mean(currentKnee_5(:,xb(end-1):xb(end)),2),1:size(currentKnee_5,1));axis tight;grid on
    axis ij


    colormap(hot.^0.5)
    filename=strcat('PreProcessingKnee_',num2str(k),'.png');
    %print('-dpng','-r100',filename)

end

%%
figure
imagesc(currentKnee_2.*uint8(imerode(kneeEdges==0,ones(4))))
colormap(bone)
%%
t1 = 255*graythresh(currentKnee_1)

[y,x]=hist(double(currentKnee_1(:)),100);

subplot(121)
bar(x(2:end),y(2:end))
subplot(122)
%imagesc(currentKnee_1.*uint8(currentKnee_1>t1))
imagesc(currentKnee_1)
colorbar


%%

kneeEdges           = edge(currentKnee_2,"canny",[],2);
%imagesc(currentKnee_2.*uint8(1-imdilate(kneeEdges,ones(2))))
kneeEdges_L = bwlabel(kneeEdges);
kneeEdges_P = regionprops(kneeEdges_L,currentKnee_2,'area','Eccentricity','MeanIntensity','Orientation','MajorAxisLength','MinorAxisLength');
imagesc(imdilate(kneeEdges_L,ones(3)))
