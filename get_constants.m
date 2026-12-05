function c = get_constants()
    persistent consts;
    if isempty(consts)
        consts.TRAIN_DIM = [52 176 164 176 164 176 52]; % (mm)
        consts.TRAIN_LOAD_1 = [1/6 1/6 1/6 1/6 1/6 1/6]; % (factor)
        consts.TRAIN_LOAD_2_0 = [0.15 0.15 0.15 0.15 0.2 0.2]; % (factor)
        consts.TRAIN_LOAD_2_1 = [0.157 0.157 0.143 0.143 0.2 0.2];
        consts.STANDARD_WIDTH = 1.27;
        consts.LOAD_FACTOR = 400; % weight of first
        consts.LOAD_TYPE = 1; % 0,1,2
        consts.E = 4000;
        consts.mu = 0.2;

% our design
        consts.LENGTH = 1260; % (mm)
        consts.MIN_HEIGHT = 100;
        consts.MAX_HEIGHT = 160;
        consts.PANEL_LENGTH = 220;
        consts.WEB_DIST = 80;
        consts.TOP_WIDTH = 100;
        consts.BOTTOM_WIDTH = 100;
        consts.IS_BOTTOM_TABS = 1;
        consts.GLUE_TAB_breadth = 4.5;
        consts.TOP_MULT = 2;
       
% design 0
        % consts.LENGTH = 1200; % (mm)
        % consts.MIN_HEIGHT = 75;
        % consts.MAX_HEIGHT = 75;
        % consts.PANEL_LENGTH = 400;
        % consts.WEB_DIST = 80;
        % consts.TOP_WIDTH = 100;
        % consts.BOTTOM_WIDTH = 80;
        % consts.IS_BOTTOM_TABS = 0;
        % consts.GLUE_TAB_breadth = 5;
        % consts.TOP_MULT = 1;
    end
    c = consts;
end